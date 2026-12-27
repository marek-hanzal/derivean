// Cohesive single-owner renderer service (277 lines): owns GPU pipeline lifecycle, selective live-overlay cache
// synchronization, arena upload orchestration, and depth/opaque draw dispatch for 3D volumetric terrain bricks.
#include "surface-volumetric-terrain/service/VolumetricTerrainRenderer.hpp"

#include "cascade-shadows/service/CascadeShadowRenderer.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "hdr-bloom/constant/HdrBloomSettings.hpp"
#include "planet-surface/service/AtmosphereLookupTextures.hpp"
#include "planet-surface/service/VolumetricCloudNoiseTextures.hpp"
#include "screen-space-occlusion/service/ScreenSpaceAmbientOcclusion.hpp"
#include "surface-clipmap/service/SurfaceLightingClipmap.hpp"
#include "surface-detail-textures/service/SurfaceDetailTextures.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainRenderConstants.hpp"
#include "surface-volumetric-terrain/fn/AcquireVolumetricTerrainPipelines.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricLiveOverlays.hpp"
#include "surface-volumetric-terrain/fn/VolumetricTerrainDrawDispatch.hpp"
#include "surface-volumetric-terrain/fn/VolumetricTerrainGpuArenaOperations.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainGpuVertex.hpp"

#include <cstdint>
#include <unordered_set>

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
    initialWarmupCompleted_ = false;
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
    const auto evictedBrickKeys = brickCache_.synchronizeRevision(explorer, planetRadiusMeters, nextSignature.revision,
                                                                  &relief, &fullCacheCleared);
    if (fullCacheCleared) {
        invalidateVolumetricTerrainGpuArenaResidentSlots(gpuArena_);
        chunkPlanCache_.clear();
        initialWarmupCompleted_ = false;
    } else {
        std::unordered_set<SurfaceChunkBoundsKey, SurfaceChunkBoundsKeyHash> evictedChunkBounds;
        evictedChunkBounds.reserve(evictedBrickKeys.size() * 2U + 1U);
        for (const auto& evictedKey : evictedBrickKeys) {
            gpuArena_.residentBricks.erase(evictedKey);
            evictedChunkBounds.insert(SurfaceChunkBoundsKey{
                .westMeters = evictedKey.originEastMeters,
                .northMeters = evictedKey.originSouthMeters,
                .edgeMeters = static_cast<std::int32_t>(evictedKey.brickEdgeMeters),
            });
        }
        const bool waterFlowSolidStateChanged = activeFrameSignature_.revision.localWaterFlowSolidStateSignature !=
                                                nextSignature.revision.localWaterFlowSolidStateSignature;
        std::erase_if(chunkPlanCache_, [&](const auto& cacheEntry) noexcept {
            const SurfaceChunkBoundsKey& bounds = cacheEntry.first;
            if (evictedChunkBounds.contains(bounds)) {
                return true;
            }
            if (waterFlowSolidStateChanged && (cacheEntry.second.hasWater || cacheEntry.second.hasConsolidatedSeaIce)) {
                return true;
            }
            const glm::dvec2 minimumChart{static_cast<double>(bounds.westMeters),
                                          static_cast<double>(bounds.northMeters)};
            const glm::dvec2 maximumChart{static_cast<double>(bounds.westMeters + bounds.edgeMeters),
                                          static_cast<double>(bounds.northMeters + bounds.edgeMeters)};
            return engine::surfaceVolumetricTerrain::detail::detectVolumetricLiveOverlayFootprintOverlap(
                       &relief, explorer, planetRadiusMeters, minimumChart, maximumChart)
                .anyActive();
        });
    }
    activeFrameSignature_ = nextSignature;
}

bool VolumetricTerrainRenderer::prepareAndUploadFrame(
    SDL_GPUCommandBuffer* commandBuffer, std::span<const glm::vec4> candidateStaticChunks,
    std::span<const SurfaceChunkCacheKey> staticFallbackAncestors,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceRelief* relief,
    double planetRadiusMeters, const PlanetSurfaceUniforms& surfaceUniforms, core::WorkQueue* workQueue,
    bool allowProgressiveStreaming, std::uint64_t landingGeneration) {
    coveredStaticChunkKeys_.clear();
    activeCoveredBrickSlots_.clear();
    activeCameraDrawableBricks_.clear();
    remainingUnbuiltBrickCount_ = 0U;
    activeUploadedTriangleCount_ = 0U;
    gpuArena_.lastUploadedBytes = 0U;

    if (device_ == nullptr || commandBuffer == nullptr || !isVolumetricTerrainEligible(relief)) {
        return true;
    }

    const auto& planetary = *relief->planetaryCells;
    ++frameCounter_;
    synchronizeFrameIdentity(explorer, *relief, planetRadiusMeters, landingGeneration);

    planVisibleVolumetricTerrainBricks(candidateStaticChunks, staticFallbackAncestors, explorer, *relief,
                                       planetRadiusMeters, explorer.chartMeters, chunkPlanCache_, plannedStaticChunks_,
                                       requestedBrickKeys_);
    if (requestedBrickKeys_.empty()) {
        return true;
    }

    const std::uint32_t buildBudget =
        allowProgressiveStreaming
            ? (initialWarmupCompleted_ ? volumetricSteadyBuildBudgetPerFrame : volumetricWarmupBuildBudgetPerFrame)
            : static_cast<std::uint32_t>(requestedBrickKeys_.size());
    const auto visibleMeshes = brickCache_.requestVisibleBricks(
        explorer, planetary, planetRadiusMeters, activeFrameSignature_.revision, requestedBrickKeys_, workQueue,
        buildBudget, &remainingUnbuiltBrickCount_, relief);
    if (remainingUnbuiltBrickCount_ == 0U) {
        initialWarmupCompleted_ = true;
    }

    if (!uploadVolumetricTerrainBricksToArena(device_, commandBuffer, gpuArena_, visibleMeshes, brickCache_,
                                              planetRadiusMeters, frameCounter_)) {
        finishVolumetricTerrainGpuArenaSubmission(gpuArena_, false);
        return false;
    }

    detail::collectAtomicCoveredVolumetricBricks(plannedStaticChunks_, brickCache_, gpuArena_, surfaceUniforms,
                                                 coveredStaticChunkKeys_, activeCoveredBrickSlots_,
                                                 activeCameraDrawableBricks_, activeUploadedTriangleCount_);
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
    const AtmosphereLookupTextures* atmosphereLookupTextures, const SurfaceDetailTextures* surfaceDetailTextures,
    const CascadeShadowRenderer* cascadeShadowRenderer, const ScreenSpaceAmbientOcclusion* screenSpaceOcclusion,
    bool useLinearHdrPipeline) const noexcept {
    if (activeCameraDrawableBricks_.empty()) {
        return;
    }
    SDL_GPUGraphicsPipeline* pipeline = useLinearHdrPipeline ? hdrDepthWritePipeline_ : sdrDepthWritePipeline_;
    if (pipeline == nullptr) {
        return;
    }

    SDL_BindGPUGraphicsPipeline(renderPass, pipeline);
    if (surfaceClipmap != nullptr) {
        surfaceClipmap->bind(renderPass);
    }
    if (volumetricCloudNoise != nullptr) {
        volumetricCloudNoise->bind(renderPass, 3U);
    }
    if (atmosphereLookupTextures != nullptr) {
        atmosphereLookupTextures->bind(renderPass, 5U);
    }
    if (surfaceDetailTextures != nullptr) {
        surfaceDetailTextures->bind(renderPass, 8U);
    }
    if (cascadeShadowRenderer != nullptr) {
        cascadeShadowRenderer->bindShadowMap(renderPass, 10U);
    }
    if (screenSpaceOcclusion != nullptr) {
        screenSpaceOcclusion->bind(renderPass, 11U);
    }

    const AtmosphereLookupSamplingUniforms resolvedLookupUniforms =
        atmosphereLookupUniforms != nullptr ? *atmosphereLookupUniforms : AtmosphereLookupSamplingUniforms{};
    SDL_PushGPUFragmentUniformData(commandBuffer, 0U, &surfaceUniforms, sizeof(surfaceUniforms));
    SDL_PushGPUFragmentUniformData(commandBuffer, 1U, &resolvedLookupUniforms, sizeof(resolvedLookupUniforms));
    SDL_PushGPUFragmentUniformData(commandBuffer, 2U, &magmaCrustUniforms, sizeof(magmaCrustUniforms));
    SDL_PushGPUFragmentUniformData(commandBuffer, 3U, &cascadeShadowUniforms, sizeof(cascadeShadowUniforms));

    detail::issueIndexedVolumetricBrickDraws(renderPass, commandBuffer, gpuArena_, surfaceUniforms,
                                             activeCameraDrawableBricks_, false, true);
}

void VolumetricTerrainRenderer::finishSubmission(bool wasSubmitted) noexcept {
    finishVolumetricTerrainGpuArenaSubmission(gpuArena_, wasSubmitted);
}

} // namespace derivean::render::world
