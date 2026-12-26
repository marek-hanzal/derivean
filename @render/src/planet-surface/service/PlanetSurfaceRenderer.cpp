#include "planet-surface/service/PlanetSurfaceRenderer.hpp"

#include "device/fn/UploadDeviceResources.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "planet-surface/fn/AcquirePlanetSurfacePipeline.hpp"
#include "planet-surface/fn/BuildSurfaceIndexGrid.hpp"
#include "planet-surface/fn/PreparePlanetSurfaceFrame.hpp"
#include "planet-surface/fn/RecordPlanetSurfaceRenderPass.hpp"
#include "planet-surface/fn/SurfaceChunkRevisionHelpers.hpp"
#include "planet-surface/fn/SurfaceGeometryBufferOperations.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"
#include "world/fn/PhysicalCameraExposure.hpp"

#include <chrono>
#include <span>
#include <utility>

namespace derivean::render::world {

using namespace engine::surfaceExplorer;

PlanetSurfaceRenderer::~PlanetSurfaceRenderer() {
    release();
}

void PlanetSurfaceRenderer::release() noexcept {
    waterSurfaceRenderer_.release();
    surfaceDetailTextures_.release();
    atmosphereLookupTextures_.release();
    skyRenderer_.release();
    oceanWaveFieldTextures_.release();
    volumetricCloudNoise_.release();
    volumetricPlumeRenderer_.release();
    surfaceClutterRenderer_.release();
    rockFormationRenderer_.release();
    dynamicVoxelRenderer_.release();
    hdrBloom_.release();
    surfaceClipmap_.release();
    releaseSurfaceGeometryGpuBuffer(device_, dynamicBuffer_);
    releaseSurfaceGeometryGpuBuffer(device_, staticBuffer_);
    if (device_ != nullptr && indices_ != nullptr) {
        SDL_ReleaseGPUBuffer(device_, indices_);
        indices_ = nullptr;
    }
    graphicsDevice_ = nullptr;
    device_ = nullptr;
    surfacePipeline_ = sdrSurfacePipeline_ = nullptr;
    cullingCache_ = {};
    chunkCache_.clear();
    lastUploadedStaticEntrySignatures_.clear();
    lastUploadedDynamicEntrySignatures_.clear();
    pendingUploadedStaticEntrySignatures_.clear();
    pendingUploadedDynamicEntrySignatures_.clear();
    lastUploadedStaticEpoch_ = pendingUploadedStaticEpoch_ = 0U;
    hasUploadedStaticBuffer_ = hasUploadedDynamicBuffer_ = hasPendingStaticUpload_ = hasPendingDynamicUpload_ =
        hasDisplayClockOrigin_ = hasExposureFrameTimestamp_ = false;
    exposureAdaptationState_ = {};
    lastTargetCameraExposureScale_ = lastCameraExposureScale_ = nominalCameraExposureScale;
}

void PlanetSurfaceRenderer::prepareSurfaceGeometry(const SurfaceExplorer& explorer, double radiusMeters,
                                                   const SurfaceRelief* relief, double displayTimeSeconds,
                                                   bool allowProgressiveChunkStreaming, bool waterRenderingVisible,
                                                   bool& staticUploadRequiredOut, bool& dynamicUploadRequiredOut) {
    const auto remeshStarted = std::chrono::steady_clock::now();
    chunkCache_.beginFrame(displayTimeSeconds, allowProgressiveChunkStreaming);
    staticChunks_.clear();
    dynamicCandidates_.clear();
    resolvedDynamicStaticOpaqueEntries_.clear();
    resolvedDynamicEntries_.clear();
    lastRemeshedStaticChunkCount_ = lastRemeshedDynamicChunkCount_ = 0U;
    const LocalSurfaceFlowSnapshot* activeFlow =
        (relief && relief->localFlow && hasValidLocalSurfaceFlowSnapshot(*relief->localFlow) &&
         !relief->localFlow->ambientOnly)
            ? relief->localFlow.get()
            : nullptr;
    bool dynamicChanged = false;
    if (activeFlow == nullptr) {
        staticChunks_.assign(visibleChunks_.begin(), visibleChunks_.end());
    } else {
        partitionVisibleSurfaceChunksByLocalFlow(visibleChunks_, *activeFlow, explorer, radiusMeters, staticChunks_,
                                                 dynamicCandidates_);
        const bool skipDynamicWaterPass =
            !waterRenderingVisible && activeFlow->fluidKind == SurfaceFlowFluidKind::Water;
        chunkCache_.resolveDynamicChunks(dynamicCandidates_, explorer, radiusMeters, *relief, *activeFlow,
                                         workQueue_.get(), staticFallbackChunks_, resolvedDynamicEntries_,
                                         lastRemeshedDynamicChunkCount_, dynamicChanged,
                                         &resolvedDynamicStaticOpaqueEntries_, skipDynamicWaterPass);
        staticChunks_.insert(staticChunks_.end(), staticFallbackChunks_.begin(), staticFallbackChunks_.end());
    }

    std::vector<SurfaceChunkCacheKey> activeDynamicCutKeys;
    if (activeFlow != nullptr) {
        collectActiveDynamicCutKeys(resolvedDynamicEntries_, resolvedDynamicStaticOpaqueEntries_, activeDynamicCutKeys);
    }
    bool staticTransitionsUpdated = false;
    chunkCache_.resolveStaticChunks(staticChunks_, explorer, radiusMeters, relief, workQueue_.get(),
                                    resolvedStaticEntries_, lastRemeshedStaticChunkCount_, &staticTransitionsUpdated,
                                    activeDynamicCutKeys);
    if (const auto& fallbackAncestors = chunkCache_.lastStaticFallbackAncestors(); !fallbackAncestors.empty()) {
        filterEntriesCoveredByStaticFallback(resolvedDynamicEntries_, fallbackAncestors);
        filterEntriesCoveredByStaticFallback(resolvedDynamicStaticOpaqueEntries_, fallbackAncestors);
    }
    resolvedStaticEntries_.insert(resolvedStaticEntries_.end(), resolvedDynamicStaticOpaqueEntries_.begin(),
                                  resolvedDynamicStaticOpaqueEntries_.end());

    evaluateSurfaceGeometryUploadRequirements(
        resolvedStaticEntries_, resolvedDynamicEntries_, staticTransitionsUpdated, dynamicChanged,
        chunkCache_.cacheEpoch(), lastUploadedStaticEpoch_, hasUploadedStaticBuffer_, hasUploadedDynamicBuffer_,
        hasPendingDynamicUpload_, dynamicBuffer_.drawCounts, lastUploadedStaticEntrySignatures_,
        lastUploadedDynamicEntrySignatures_, staticUploadRequiredOut, dynamicUploadRequiredOut);
    lastRemeshMilliseconds_ =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - remeshStarted).count();
}

bool PlanetSurfaceRenderer::initialize(const device::GraphicsDevice& graphicsDevice) {
    if (device_ != nullptr) {
        return true;
    }
    graphicsDevice_ = &graphicsDevice;
    device_ = graphicsDevice.deviceHandle();
    swapchainFormat_ = graphicsDevice.swapchainFormat();
    if (device_ == nullptr) {
        graphicsDevice_ = nullptr;
        return SDL_SetError("PlanetSurfaceRenderer requires an initialized graphics device");
    }
    surfacePipeline_ =
        acquirePlanetSurfacePipeline(graphicsDevice, PlanetSurfacePipelineKind::Surface, hdrSceneTextureFormat);
    sdrSurfacePipeline_ =
        acquirePlanetSurfacePipeline(graphicsDevice, PlanetSurfacePipelineKind::Surface, swapchainFormat_);
    constexpr auto indices = buildSurfaceIndexGridWithSkirts();
    indices_ = device::uploadGpuBuffer(device_, SDL_GPU_BUFFERUSAGE_INDEX, std::as_bytes(std::span{indices}));
    workQueue_ = workQueue_ ? std::move(workQueue_) : createPlanetSurfaceWorkQueue();
    if (surfacePipeline_ == nullptr || sdrSurfacePipeline_ == nullptr || indices_ == nullptr ||
        !skyRenderer_.initialize(graphicsDevice) || !surfaceClipmap_.initialize(graphicsDevice) ||
        !hdrBloom_.initialize(graphicsDevice) || !rockFormationRenderer_.initialize(graphicsDevice) ||
        !surfaceClutterRenderer_.initialize(graphicsDevice) || !dynamicVoxelRenderer_.initialize(graphicsDevice) ||
        !volumetricPlumeRenderer_.initialize(graphicsDevice) ||
        !volumetricCloudNoise_.initialize(device_, workQueue_.get()) || !oceanWaveFieldTextures_.initialize(device_) ||
        !atmosphereLookupTextures_.initialize(graphicsDevice) ||
        !surfaceDetailTextures_.initialize(device_, workQueue_.get()) ||
        !waterSurfaceRenderer_.initialize(graphicsDevice)) {
        release();
        return false;
    }
    return true;
}

bool PlanetSurfaceRenderer::draw(SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget,
                                 SDL_GPUTexture* depthTarget, const SpaceSkyTextures& skyTextures,
                                 const SurfaceExplorer& explorer, const SurfaceChunkStream& stream, double radiusMeters,
                                 float aspectRatio, const SpaceSkyLayout& skyLayout, const SurfaceRelief* relief,
                                 const PlanetSurfaceDrawOptions& options) {
    if (device_ == nullptr || surfacePipeline_ == nullptr || colorTarget == nullptr || depthTarget == nullptr) {
        return false;
    }
    PlanetSurfacePreparedFrame preparedFrame{};
    if (!preparePlanetSurfaceFrame(
            commands, explorer, stream, radiusMeters, aspectRatio, skyLayout, relief, options, workQueue_.get(),
            cullingCache_, surfaceClipmap_, oceanWaveFieldTextures_, exposureAdaptationState_, displayClockOrigin_,
            hasDisplayClockOrigin_, lastExposureFrameTimestamp_, hasExposureFrameTimestamp_,
            lastTargetCameraExposureScale_, lastCameraExposureScale_, visibleChunks_, preparedFrame)) {
        return false;
    }
    bool staticUploadRequired = false, dynamicUploadRequired = false;
    prepareSurfaceGeometry(explorer, radiusMeters, relief, preparedFrame.displayTimeSeconds,
                           options.allowProgressiveChunkStreaming, options.waterRenderingVisible, staticUploadRequired,
                           dynamicUploadRequired);
    const auto gpuEncodeStarted = std::chrono::steady_clock::now();
    lastUploadedGeometryBytes_ = 0U;
    if (staticUploadRequired) {
        hasUploadedStaticBuffer_ = hasPendingStaticUpload_ = false;
    }
    if (dynamicUploadRequired) {
        hasUploadedDynamicBuffer_ = hasPendingDynamicUpload_ = false;
    }
    if (!uploadPlanetSurfaceFrameResources(
            device_, commands, staticUploadRequired, dynamicUploadRequired, staticBuffer_, dynamicBuffer_,
            resolvedStaticEntries_, resolvedDynamicEntries_, rockFormationRenderer_, surfaceClutterRenderer_,
            dynamicVoxelRenderer_, volumetricPlumeRenderer_, explorer, preparedFrame.explorerView, radiusMeters,
            aspectRatio, relief, workQueue_.get(), options, lastUploadedGeometryBytes_)) {
        finishSubmission(false);
        return false;
    }
    if (!recordPlanetSurfaceRenderPasses(PlanetSurfacePassInputs{
            .graphicsDevice = graphicsDevice_,
            .commandBuffer = commands,
            .colorTarget = colorTarget,
            .depthTarget = depthTarget,
            .swapchainFormat = swapchainFormat_,
            .surfacePipeline = surfacePipeline_,
            .sdrSurfacePipeline = sdrSurfacePipeline_,
            .skyRenderer = &skyRenderer_,
            .indexBuffer = indices_,
            .staticGeometryBuffer = &staticBuffer_,
            .dynamicGeometryBuffer = &dynamicBuffer_,
            .surfaceClipmap = &surfaceClipmap_,
            .skyTextures = &skyTextures,
            .volumetricCloudNoise = &volumetricCloudNoise_,
            .oceanWaveFieldTextures = &oceanWaveFieldTextures_,
            .atmosphereLookupTextures = &atmosphereLookupTextures_,
            .surfaceDetailTextures = &surfaceDetailTextures_,
            .waterSurfaceRenderer = &waterSurfaceRenderer_,
            .rockFormationRenderer = &rockFormationRenderer_,
            .surfaceClutterRenderer = &surfaceClutterRenderer_,
            .dynamicVoxelRenderer = &dynamicVoxelRenderer_,
            .volumetricPlumeRenderer = &volumetricPlumeRenderer_,
            .hdrBloomPostProcess = &hdrBloom_,
            .preparedFrame = &preparedFrame,
            .relief = relief,
            .drawOptions = &options,
        })) {
        finishSubmission(false);
        return false;
    }

    if (staticUploadRequired) {
        captureCachedSurfaceEntrySignatures(resolvedStaticEntries_, pendingUploadedStaticEntrySignatures_);
        pendingUploadedStaticEpoch_ = chunkCache_.cacheEpoch();
        hasPendingStaticUpload_ = true;
    }
    if (dynamicUploadRequired) {
        captureCachedSurfaceEntrySignatures(resolvedDynamicEntries_, pendingUploadedDynamicEntrySignatures_);
        hasPendingDynamicUpload_ = true;
    }
    lastGpuEncodeMilliseconds_ =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - gpuEncodeStarted).count();
    return true;
}

void PlanetSurfaceRenderer::finishSubmission(bool wasSubmitted) noexcept {
    finalizePendingSurfaceUploadState(wasSubmitted, hasPendingStaticUpload_, hasPendingDynamicUpload_,
                                      hasUploadedStaticBuffer_, hasUploadedDynamicBuffer_, lastUploadedStaticEpoch_,
                                      pendingUploadedStaticEpoch_, lastUploadedStaticEntrySignatures_,
                                      pendingUploadedStaticEntrySignatures_, lastUploadedDynamicEntrySignatures_,
                                      pendingUploadedDynamicEntrySignatures_);
    finishSurfaceGeometryGpuBufferSubmission(staticBuffer_, wasSubmitted);
    finishSurfaceGeometryGpuBufferSubmission(dynamicBuffer_, wasSubmitted);
    surfaceClipmap_.finishSubmission(wasSubmitted);
    oceanWaveFieldTextures_.finishSubmission(wasSubmitted);
    atmosphereLookupTextures_.finishSubmission(wasSubmitted);
    waterSurfaceRenderer_.finishSubmission(wasSubmitted);
    rockFormationRenderer_.finishSubmission(wasSubmitted);
    surfaceClutterRenderer_.finishSubmission(wasSubmitted);
    dynamicVoxelRenderer_.finishSubmission(wasSubmitted);
}

} // namespace derivean::render::world
