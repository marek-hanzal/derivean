#include "planet-surface/service/PlanetSurfaceRenderer.hpp"

#include "device/fn/UploadDeviceResources.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "planet-surface/fn/AcquirePlanetSurfacePipeline.hpp"
#include "planet-surface/fn/BuildSurfaceIndexGrid.hpp"
#include "planet-surface/fn/PreparePlanetSurfaceFrame.hpp"
#include "planet-surface/fn/RecordPlanetSurfaceRenderPass.hpp"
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
    oceanWaveFieldTextures_.release();
    volumetricCloudNoise_.release();
    volumetricPlumeRenderer_.release();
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
    surfacePipeline_ = skyPipeline_ = vacuumSkyPipeline_ = sdrSurfacePipeline_ = sdrSkyPipeline_ =
        sdrVacuumSkyPipeline_ = nullptr;
    cullingCache_ = {};
    chunkCache_.clear();
    lastUploadedStaticChunks_.clear();
    pendingUploadedStaticChunks_.clear();
    lastUploadedStaticEpoch_ = pendingUploadedStaticEpoch_ = 0U;
    hasUploadedStaticBuffer_ = hasUploadedDynamicBuffer_ = hasPendingStaticUpload_ = hasPendingDynamicUpload_ =
        hasDisplayClockOrigin_ = hasExposureFrameTimestamp_ = false;
    exposureAdaptationState_ = {};
    lastTargetCameraExposureScale_ = lastCameraExposureScale_ = nominalCameraExposureScale;
}

void PlanetSurfaceRenderer::prepareSurfaceGeometry(const SurfaceExplorer& explorer, double radiusMeters,
                                                   const SurfaceRelief* relief, double displayTimeSeconds,
                                                   bool& staticUploadRequiredOut, bool& dynamicUploadRequiredOut) {
    const auto remeshStarted = std::chrono::steady_clock::now();
    chunkCache_.beginFrame(displayTimeSeconds);
    staticChunks_.clear();
    dynamicCandidates_.clear();
    resolvedDynamicEntries_.clear();
    lastRemeshedStaticChunkCount_ = 0U;
    lastRemeshedDynamicChunkCount_ = 0U;

    const LocalSurfaceFlowSnapshot* activeFlow =
        (relief && relief->localFlow && hasValidLocalSurfaceFlowSnapshot(*relief->localFlow) &&
         !relief->localFlow->ambientOnly)
            ? relief->localFlow.get()
            : nullptr;
    if (activeFlow == nullptr) {
        staticChunks_.assign(visibleChunks_.begin(), visibleChunks_.end());
        dynamicBuffer_.drawCounts = {};
        hasUploadedDynamicBuffer_ = false;
        hasPendingDynamicUpload_ = false;
        dynamicUploadRequiredOut = false;
    } else {
        partitionVisibleSurfaceChunksByLocalFlow(visibleChunks_, *activeFlow, explorer, radiusMeters, staticChunks_,
                                                 dynamicCandidates_);
        bool dynamicChanged = false;
        chunkCache_.resolveDynamicChunks(dynamicCandidates_, explorer, radiusMeters, *relief, *activeFlow,
                                         workQueue_.get(), staticFallbackChunks_, resolvedDynamicEntries_,
                                         lastRemeshedDynamicChunkCount_, dynamicChanged);
        staticChunks_.insert(staticChunks_.end(), staticFallbackChunks_.begin(), staticFallbackChunks_.end());
        if (resolvedDynamicEntries_.empty()) {
            dynamicBuffer_.drawCounts = {};
            hasUploadedDynamicBuffer_ = false;
            hasPendingDynamicUpload_ = false;
            dynamicUploadRequiredOut = false;
        } else {
            dynamicUploadRequiredOut = dynamicChanged || !hasUploadedDynamicBuffer_;
        }
    }

    bool staticTransitionsUpdated = false;
    chunkCache_.resolveStaticChunks(staticChunks_, explorer, radiusMeters, relief, workQueue_.get(),
                                    resolvedStaticEntries_, lastRemeshedStaticChunkCount_, &staticTransitionsUpdated);
    const bool staticUnchanged = hasUploadedStaticBuffer_ && lastRemeshedStaticChunkCount_ == 0U &&
                                 !staticTransitionsUpdated && lastUploadedStaticEpoch_ == chunkCache_.cacheEpoch() &&
                                 lastUploadedStaticChunks_ == staticChunks_;
    staticUploadRequiredOut = !staticUnchanged;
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
    const auto acquirePipeline = [&](PlanetSurfacePipelineKind kind, SDL_GPUTextureFormat format) {
        return acquirePlanetSurfacePipeline(graphicsDevice, kind, format);
    };
    surfacePipeline_ = acquirePipeline(PlanetSurfacePipelineKind::Surface, hdrSceneTextureFormat);
    skyPipeline_ = acquirePipeline(PlanetSurfacePipelineKind::AtmosphericSky, hdrSceneTextureFormat);
    vacuumSkyPipeline_ = acquirePipeline(PlanetSurfacePipelineKind::VacuumSky, hdrSceneTextureFormat);
    sdrSurfacePipeline_ = acquirePipeline(PlanetSurfacePipelineKind::Surface, swapchainFormat_);
    sdrSkyPipeline_ = acquirePipeline(PlanetSurfacePipelineKind::AtmosphericSky, swapchainFormat_);
    sdrVacuumSkyPipeline_ = acquirePipeline(PlanetSurfacePipelineKind::VacuumSky, swapchainFormat_);
    constexpr auto indices = buildSurfaceIndexGrid();
    indices_ = device::uploadGpuBuffer(device_, SDL_GPU_BUFFERUSAGE_INDEX, std::as_bytes(std::span{indices}));
    if (!workQueue_) {
        workQueue_ = createPlanetSurfaceWorkQueue();
    }
    if (surfacePipeline_ == nullptr || skyPipeline_ == nullptr || vacuumSkyPipeline_ == nullptr ||
        sdrSurfacePipeline_ == nullptr || sdrSkyPipeline_ == nullptr || sdrVacuumSkyPipeline_ == nullptr ||
        indices_ == nullptr || !surfaceClipmap_.initialize(graphicsDevice) || !hdrBloom_.initialize(graphicsDevice) ||
        !dynamicVoxelRenderer_.initialize(graphicsDevice) || !volumetricPlumeRenderer_.initialize(graphicsDevice) ||
        !volumetricCloudNoise_.initialize(device_, workQueue_.get()) || !oceanWaveFieldTextures_.initialize(device_) ||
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
    if (device_ == nullptr || surfacePipeline_ == nullptr || skyPipeline_ == nullptr || vacuumSkyPipeline_ == nullptr ||
        colorTarget == nullptr || depthTarget == nullptr) {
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

    bool staticUploadRequired = false;
    bool dynamicUploadRequired = false;
    prepareSurfaceGeometry(explorer, radiusMeters, relief, preparedFrame.displayTimeSeconds, staticUploadRequired,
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
            resolvedStaticEntries_, resolvedDynamicEntries_, dynamicVoxelRenderer_, volumetricPlumeRenderer_, explorer,
            preparedFrame.explorerView, radiusMeters, options, lastUploadedGeometryBytes_)) {
        surfaceClipmap_.finishSubmission(false);
        oceanWaveFieldTextures_.finishSubmission(false);
        return false;
    }

    const PlanetSurfacePassInputs passInputs{
        .graphicsDevice = graphicsDevice_,
        .commandBuffer = commands,
        .colorTarget = colorTarget,
        .depthTarget = depthTarget,
        .swapchainFormat = swapchainFormat_,
        .surfacePipeline = surfacePipeline_,
        .skyPipeline = skyPipeline_,
        .vacuumSkyPipeline = vacuumSkyPipeline_,
        .sdrSurfacePipeline = sdrSurfacePipeline_,
        .sdrSkyPipeline = sdrSkyPipeline_,
        .sdrVacuumSkyPipeline = sdrVacuumSkyPipeline_,
        .indexBuffer = indices_,
        .staticGeometryBuffer = &staticBuffer_,
        .dynamicGeometryBuffer = &dynamicBuffer_,
        .surfaceClipmap = &surfaceClipmap_,
        .skyTextures = &skyTextures,
        .volumetricCloudNoise = &volumetricCloudNoise_,
        .oceanWaveFieldTextures = &oceanWaveFieldTextures_,
        .waterSurfaceRenderer = &waterSurfaceRenderer_,
        .dynamicVoxelRenderer = &dynamicVoxelRenderer_,
        .volumetricPlumeRenderer = &volumetricPlumeRenderer_,
        .hdrBloomPostProcess = &hdrBloom_,
        .preparedFrame = &preparedFrame,
        .relief = relief,
        .drawOptions = &options,
    };
    if (!recordPlanetSurfaceRenderPasses(passInputs)) {
        surfaceClipmap_.finishSubmission(false);
        oceanWaveFieldTextures_.finishSubmission(false);
        waterSurfaceRenderer_.finishSubmission(false);
        return false;
    }

    if (staticUploadRequired) {
        pendingUploadedStaticChunks_ = staticChunks_;
        pendingUploadedStaticEpoch_ = chunkCache_.cacheEpoch();
        hasPendingStaticUpload_ = true;
    }
    if (dynamicUploadRequired) {
        hasPendingDynamicUpload_ = true;
    }
    lastGpuEncodeMilliseconds_ =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - gpuEncodeStarted).count();
    return true;
}

void PlanetSurfaceRenderer::finishSubmission(bool wasSubmitted) noexcept {
    if (wasSubmitted) {
        if (hasPendingStaticUpload_) {
            lastUploadedStaticChunks_ = std::move(pendingUploadedStaticChunks_);
            lastUploadedStaticEpoch_ = pendingUploadedStaticEpoch_;
            hasUploadedStaticBuffer_ = true;
        }
        if (hasPendingDynamicUpload_) {
            hasUploadedDynamicBuffer_ = true;
        }
    }
    pendingUploadedStaticChunks_.clear();
    pendingUploadedStaticEpoch_ = 0U;
    hasPendingStaticUpload_ = hasPendingDynamicUpload_ = false;
    surfaceClipmap_.finishSubmission(wasSubmitted);
    oceanWaveFieldTextures_.finishSubmission(wasSubmitted);
    waterSurfaceRenderer_.finishSubmission(wasSubmitted);
}

} // namespace derivean::render::world
