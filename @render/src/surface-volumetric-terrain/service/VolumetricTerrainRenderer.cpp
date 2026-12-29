#include "surface-volumetric-terrain/service/VolumetricTerrainRenderer.hpp"

#include "cascade-shadows/service/CascadeShadowRenderer.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "hdr-bloom/constant/HdrBloomSettings.hpp"
#include "planet-surface/constant/SurfaceUploadBudgetConstants.hpp"
#include "planet-surface/service/AtmosphereLookupTextures.hpp"
#include "planet-surface/service/VolumetricCloudNoiseTextures.hpp"
#include "screen-space-occlusion/service/ScreenSpaceAmbientOcclusion.hpp"
#include "stratified-continuum/fn/EnsureNearFieldStratifiedTiles.hpp"
#include "surface-clipmap/service/SurfaceLightingClipmap.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainRenderConstants.hpp"
#include "surface-volumetric-terrain/fn/AcquireVolumetricTerrainPipelines.hpp"
#include "surface-volumetric-terrain/fn/VolumetricTerrainDrawDispatch.hpp"
#include "surface-volumetric-terrain/fn/VolumetricTerrainGpuArenaOperations.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainGpuVertex.hpp"

#include <cstdint>

namespace derivean::render::world {

VolumetricTerrainRenderer::~VolumetricTerrainRenderer() {
    release();
}

bool VolumetricTerrainRenderer::initialize(const device::GraphicsDevice& graphicsDevice) {
    if (device_ != nullptr) {
        return true;
    }
    device_ = graphicsDevice.deviceHandle();
    if (device_ == nullptr) {
        return false;
    }
    const SDL_GPUTextureFormat swapchainFormat = graphicsDevice.swapchainFormat();
    hdrDepthWritePipeline_ = acquireVolumetricTerrainOpaquePipeline(graphicsDevice, hdrSceneTextureFormat);
    sdrDepthWritePipeline_ = acquireVolumetricTerrainOpaquePipeline(graphicsDevice, swapchainFormat);
    shadowDepthPipeline_ = acquireVolumetricTerrainDepthPipeline(graphicsDevice, SurfaceDepthPassMode::ShadowCascade);
    prepassDepthPipeline_ =
        acquireVolumetricTerrainDepthPipeline(graphicsDevice, SurfaceDepthPassMode::CameraDepthPrepass);
    if (hdrDepthWritePipeline_ == nullptr || sdrDepthWritePipeline_ == nullptr || shadowDepthPipeline_ == nullptr ||
        prepassDepthPipeline_ == nullptr) {
        release();
        return false;
    }
    return true;
}

void VolumetricTerrainRenderer::release() noexcept {
    releaseVolumetricTerrainGpuArena(device_, gpuArena_);
    brickCache_.invalidate();
    chunkPlanCache_.clear();
    plannedStaticChunks_.clear();
    requestedBrickKeys_.clear();
    coveredStaticChunkKeys_.clear();
    activeCoveredBrickSlots_.clear();
    activeCameraDrawableBricks_.clear();
    activeFrameSignature_ = {};
    device_ = nullptr;
    hdrDepthWritePipeline_ = sdrDepthWritePipeline_ = nullptr;
    shadowDepthPipeline_ = prepassDepthPipeline_ = nullptr;
    frameCounter_ = chartReanchorEpoch_ = 0U;
    initialWarmupCompleted_ = hasPendingNearFieldStratifiedTiles_ = hasPendingGpuUpload_ = false;
    remainingUnbuiltBrickCount_ = activeUploadedTriangleCount_ = 0U;
}

std::size_t VolumetricTerrainRenderer::allocatedGpuBytes() const noexcept {
    return static_cast<std::size_t>(gpuArena_.vertexCapacityCount) * sizeof(VolumetricTerrainGpuVertex) +
           static_cast<std::size_t>(gpuArena_.indexCapacityCount) * sizeof(std::uint16_t);
}

void VolumetricTerrainRenderer::synchronizeFrameIdentity(const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                         const engine::surfaceExplorer::SurfaceRelief& relief,
                                                         double planetRadiusMeters, std::uint64_t landingGeneration) {
    const auto& planetary = *relief.planetaryCells;
    const bool chartAxesChanged =
        activeFrameSignature_.initialized &&
        (activeFrameSignature_.chartUp != explorer.up || activeFrameSignature_.chartEast != explorer.east ||
         activeFrameSignature_.planetRadiusMeters != planetRadiusMeters);
    if (chartAxesChanged) {
        ++chartReanchorEpoch_;
    }
    const ActiveFrameSignature nextSignature{
        .revision = engine::surfaceVolumetricTerrain::buildVolumetricTerrainCacheRevision(relief, chartReanchorEpoch_),
        .planetSeed = planetary.planetSeed,
        .sourceRunIdentity = planetary.sourceRunIdentity,
        .landingGeneration = landingGeneration,
        .chartUp = explorer.up,
        .chartEast = explorer.east,
        .planetRadiusMeters = planetRadiusMeters,
        .initialized = true,
    };
    if (activeFrameSignature_.initialized && nextSignature == activeFrameSignature_) {
        return;
    }
    const bool baseIdentityChanged =
        !activeFrameSignature_.initialized ||
        !activeFrameSignature_.revision.matchesBasePlanetaryRevision(nextSignature.revision) ||
        activeFrameSignature_.planetSeed != nextSignature.planetSeed ||
        activeFrameSignature_.sourceRunIdentity != nextSignature.sourceRunIdentity ||
        activeFrameSignature_.landingGeneration != nextSignature.landingGeneration ||
        activeFrameSignature_.chartUp != nextSignature.chartUp ||
        activeFrameSignature_.chartEast != nextSignature.chartEast ||
        activeFrameSignature_.planetRadiusMeters != nextSignature.planetRadiusMeters;
    if (baseIdentityChanged) {
        brickCache_.invalidate();
        invalidateVolumetricTerrainGpuArenaResidentSlots(gpuArena_);
        chunkPlanCache_.clear();
        activeFrameSignature_ = nextSignature;
        initialWarmupCompleted_ = false;
        return;
    }

    bool fullCacheCleared = false;
    std::vector<std::shared_ptr<const engine::surfaceVolumetricTerrain::VolumetricTerrainBrickMesh>> evictedMeshes;
    const auto evictedBrickKeys = brickCache_.synchronizeRevision(explorer, planetRadiusMeters, nextSignature.revision,
                                                                  &relief, &fullCacheCleared, &evictedMeshes);
    if (fullCacheCleared) {
        invalidateVolumetricTerrainGpuArenaResidentSlots(gpuArena_);
        chunkPlanCache_.clear();
        initialWarmupCompleted_ = false;
    } else {
        // Double-buffered stale-revision retention: keep resident GPU slots visible until rebuilt replacements upload
        // atomically so ticking live localFlow revisions never drop Band A bricks or flash Band B beneath them.
        for (std::size_t index = 0U; index < evictedBrickKeys.size(); ++index) {
            const auto& evictedKey = evictedBrickKeys[index];
            if (const auto slotIterator = gpuArena_.residentBricks.find(evictedKey);
                slotIterator != gpuArena_.residentBricks.end()) {
                slotIterator->second.staleContent = true;
                if (index < evictedMeshes.size() && evictedMeshes[index]) {
                    gpuArena_.retainedStaleMeshes.insert_or_assign(evictedKey, evictedMeshes[index]);
                }
            }
        }
        invalidateVolumetricChunkPlanCacheForOverlayRevisionChange(chunkPlanCache_, activeFrameSignature_.revision,
                                                                   nextSignature.revision, evictedBrickKeys, explorer,
                                                                   relief, planetRadiusMeters);
    }
    activeFrameSignature_ = nextSignature;
}

bool VolumetricTerrainRenderer::prepareAndUploadFrame(
    SDL_GPUCommandBuffer* commandBuffer, std::span<const glm::vec4> candidateBandAChunks,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceRelief* relief,
    double planetRadiusMeters, const PlanetSurfaceUniforms& surfaceUniforms, core::WorkQueue* workQueue,
    bool allowProgressiveStreaming, std::uint64_t landingGeneration, double gpuUploadBudgetMilliseconds,
    double* recordedUploadMillisecondsOut, const CoveredVolumetricStaticChunkSet* cameraOwnedKeys,
    const CoveredVolumetricStaticChunkSet* nonCameraBandOwnedKeys) {
    coveredStaticChunkKeys_.clear();
    activeCoveredBrickSlots_.clear();
    activeCameraDrawableBricks_.clear();
    remainingUnbuiltBrickCount_ = activeUploadedTriangleCount_ = 0U;
    hasPendingNearFieldStratifiedTiles_ = hasPendingGpuUpload_ = false;
    gpuArena_.lastUploadedBytes = 0U;
    if (device_ == nullptr || commandBuffer == nullptr || !isVolumetricTerrainEligible(relief)) {
        return true;
    }
    const auto& planetary = *relief->planetaryCells;
    ++frameCounter_;
    static_cast<void>(engine::stratifiedContinuum::ensureNearFieldStratifiedMatterVolumeTiles(
        relief, engine::surfaceExplorer::surfaceGroundDirection(explorer, planetRadiusMeters), planetRadiusMeters,
        workQueue, allowProgressiveStreaming ? 1U : 5U, &hasPendingNearFieldStratifiedTiles_));
    synchronizeFrameIdentity(explorer, *relief, planetRadiusMeters, landingGeneration);
    planVisibleVolumetricTerrainBricks(candidateBandAChunks, explorer, *relief, planetRadiusMeters,
                                       explorer.chartMeters, chunkPlanCache_, plannedStaticChunks_, requestedBrickKeys_,
                                       cameraOwnedKeys, workQueue);
    if (requestedBrickKeys_.empty()) {
        return true;
    }
    const std::uint32_t buildBudget =
        allowProgressiveStreaming
            ? (initialWarmupCompleted_ ? volumetricSteadyBuildBudgetPerFrame : volumetricWarmupBuildBudgetPerFrame)
            : static_cast<std::uint32_t>(requestedBrickKeys_.size());
    const auto visibleMeshes = brickCache_.requestVisibleBricks(
        explorer, planetary, planetRadiusMeters, activeFrameSignature_.revision, requestedBrickKeys_, workQueue,
        buildBudget, &remainingUnbuiltBrickCount_, relief, false, false);
    if (!gpuArena_.retainedStaleMeshes.empty()) {
        for (const auto& brickKey : requestedBrickKeys_) {
            if (const auto residentMesh = brickCache_.findResidentBrick(brickKey);
                residentMesh && residentMesh->valid && residentMesh->empty) {
                gpuArena_.residentBricks.erase(brickKey);
                gpuArena_.retainedStaleMeshes.erase(brickKey);
            }
        }
    }
    if (remainingUnbuiltBrickCount_ == 0U) {
        initialWarmupCompleted_ = true;
    }
    const std::size_t uploadByteCap = allowProgressiveStreaming ? maximumProgressiveVolumetricUploadBytesPerFrame : 0U;
    if (!uploadVolumetricTerrainBricksToArena(device_, commandBuffer, gpuArena_, visibleMeshes, brickCache_,
                                              planetRadiusMeters, frameCounter_, uploadByteCap,
                                              allowProgressiveStreaming ? gpuUploadBudgetMilliseconds : -1.0,
                                              &hasPendingGpuUpload_, recordedUploadMillisecondsOut)) {
        finishVolumetricTerrainGpuArenaSubmission(gpuArena_, false);
        return false;
    }
    detail::collectAtomicCoveredVolumetricBricks(
        plannedStaticChunks_, chunkPlanCache_, brickCache_, gpuArena_, surfaceUniforms, frameCounter_, cameraOwnedKeys,
        nonCameraBandOwnedKeys, coveredStaticChunkKeys_, activeCoveredBrickSlots_, activeCameraDrawableBricks_,
        activeUploadedTriangleCount_);
    return true;
}

void VolumetricTerrainRenderer::drawDepthOnly(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                                              const PlanetSurfaceUniforms& passUniforms,
                                              SurfaceDepthPassMode depthPassMode) const noexcept {
    const bool isShadowCascade = depthPassMode == SurfaceDepthPassMode::ShadowCascade;
    SDL_GPUGraphicsPipeline* pipeline = isShadowCascade ? shadowDepthPipeline_ : prepassDepthPipeline_;
    if (pipeline == nullptr) {
        return;
    }
    const std::span<const VolumetricTerrainGpuBrickSlot> slots =
        isShadowCascade ? std::span<const VolumetricTerrainGpuBrickSlot>{activeCoveredBrickSlots_}
                        : std::span<const VolumetricTerrainGpuBrickSlot>{activeCameraDrawableBricks_};
    if (slots.empty()) {
        return;
    }
    SDL_BindGPUGraphicsPipeline(renderPass, pipeline);
    detail::issueIndexedVolumetricBrickDraws(renderPass, commandBuffer, gpuArena_, passUniforms, slots, isShadowCascade,
                                             false);
}

void VolumetricTerrainRenderer::drawOpaque(
    SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer, const PlanetSurfaceUniforms& surfaceUniforms,
    const AtmosphereLookupSamplingUniforms* atmosphereLookupUniforms,
    const MagmaCrustShaderUniforms& magmaCrustUniforms, const CascadeShadowShaderUniforms& cascadeShadowUniforms,
    const SurfaceLightingClipmap* surfaceClipmap, const VolumetricCloudNoiseTextures* volumetricCloudNoise,
    const AtmosphereLookupTextures* atmosphereLookupTextures, const CascadeShadowRenderer* cascadeShadowRenderer,
    const ScreenSpaceAmbientOcclusion* screenSpaceOcclusion, bool useLinearHdrPipeline) const noexcept {
    SDL_GPUGraphicsPipeline* pipeline = useLinearHdrPipeline ? hdrDepthWritePipeline_ : sdrDepthWritePipeline_;
    detail::issueVolumetricTerrainOpaqueDraw(
        renderPass, commandBuffer, pipeline, gpuArena_, activeCameraDrawableBricks_, surfaceUniforms,
        atmosphereLookupUniforms, magmaCrustUniforms, cascadeShadowUniforms, surfaceClipmap, volumetricCloudNoise,
        atmosphereLookupTextures, cascadeShadowRenderer, screenSpaceOcclusion);
}

void VolumetricTerrainRenderer::finishSubmission(bool wasSubmitted) noexcept {
    finishVolumetricTerrainGpuArenaSubmission(gpuArena_, wasSubmitted);
}

} // namespace derivean::render::world
