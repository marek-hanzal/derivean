#include "planet-surface/service/PlanetSurfaceRenderer.hpp"

#include "device/fn/UploadDeviceResources.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "planet-surface/fn/AcquirePlanetSurfacePipeline.hpp"
#include "planet-surface/fn/BuildSurfaceIndexGrid.hpp"
#include "planet-surface/fn/PreparePlanetSurfaceFrame.hpp"
#include "planet-surface/fn/PreparePlanetSurfaceGeometry.hpp"
#include "planet-surface/fn/RecordPlanetSurfaceRenderPass.hpp"
#include "planet-surface/fn/SurfaceChunkRevisionHelpers.hpp"
#include "planet-surface/fn/SurfaceGeometryBufferOperations.hpp"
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
    dynamicVoxelRenderer_.release();
    horizonEnvelopeRenderer_.release();
    breaklineMeshletRenderer_.release();
    volumetricTerrainRenderer_.release();
    screenSpaceOcclusion_.release();
    cascadeShadowRenderer_.release();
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
    uploadState_ = {};
    geometryState_ = {};
    clockAndExposure_ = {};
    clockAndExposure_.lastTargetCameraExposureScale = clockAndExposure_.lastCameraExposureScale =
        nominalCameraExposureScale;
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
    if (!sharedWorkQueue_ && !workQueue_) {
        workQueue_ = createPlanetSurfaceWorkQueue();
    }
    core::WorkQueue* const activeWorkQueue = sharedWorkQueue_ ? sharedWorkQueue_.get() : workQueue_.get();
    if (surfacePipeline_ == nullptr || sdrSurfacePipeline_ == nullptr || indices_ == nullptr ||
        !skyRenderer_.initialize(graphicsDevice) || !surfaceClipmap_.initialize(graphicsDevice) ||
        !hdrBloom_.initialize(graphicsDevice) || !cascadeShadowRenderer_.initialize(graphicsDevice) ||
        !screenSpaceOcclusion_.initialize(graphicsDevice) || !volumetricTerrainRenderer_.initialize(graphicsDevice) ||
        !breaklineMeshletRenderer_.initialize(graphicsDevice) || !horizonEnvelopeRenderer_.initialize(graphicsDevice) ||
        !dynamicVoxelRenderer_.initialize(graphicsDevice) || !volumetricPlumeRenderer_.initialize(graphicsDevice) ||
        !volumetricCloudNoise_.initialize(device_, activeWorkQueue) || !oceanWaveFieldTextures_.initialize(device_) ||
        !atmosphereLookupTextures_.initialize(graphicsDevice) ||
        !surfaceDetailTextures_.initialize(device_, activeWorkQueue) ||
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
    core::WorkQueue* const activeWorkQueue = sharedWorkQueue_ ? sharedWorkQueue_.get() : workQueue_.get();
    PlanetSurfacePreparedFrame preparedFrame{};
    if (!preparePlanetSurfaceFrame(
            commands, explorer, stream, radiusMeters, aspectRatio, skyLayout, relief, options, activeWorkQueue,
            cullingCache_, surfaceClipmap_, oceanWaveFieldTextures_, clockAndExposure_.exposureAdaptation,
            clockAndExposure_.displayClockOrigin, clockAndExposure_.hasDisplayClockOrigin,
            clockAndExposure_.lastExposureFrameTimestamp, clockAndExposure_.hasExposureFrameTimestamp,
            clockAndExposure_.lastTargetCameraExposureScale, clockAndExposure_.lastCameraExposureScale,
            geometryState_.visibleChunks, preparedFrame)) {
        return false;
    }
    bool staticTransitionsUpdated = false, dynamicChanged = false;
    preparePlanetSurfaceGeometry(chunkCache_, geometryState_, explorer, stream, radiusMeters, relief,
                                 preparedFrame.displayTimeSeconds, options.allowProgressiveChunkStreaming,
                                 activeWorkQueue, staticTransitionsUpdated, dynamicChanged);

    const auto gpuEncodeStarted = std::chrono::steady_clock::now();
    clockAndExposure_.lastUploadedGeometryBytes = 0U;
    bool staticUploadRequired = false, dynamicUploadRequired = false;
    const PlanetSurfaceUploadInputs uploadInputs{device_,
                                                 commands,
                                                 geometryState_.staticChunks,
                                                 geometryState_.volumetricCandidateChunks,
                                                 chunkCache_.lastStaticFallbackAncestors(),
                                                 geometryState_.resolvedStaticEntries,
                                                 geometryState_.resolvedDynamicEntries,
                                                 staticTransitionsUpdated,
                                                 dynamicChanged,
                                                 chunkCache_.cacheEpoch(),
                                                 clockAndExposure_.currentLandingGeneration,
                                                 options.allowProgressiveChunkStreaming,
                                                 &uploadState_,
                                                 &staticBuffer_,
                                                 &dynamicBuffer_,
                                                 &volumetricTerrainRenderer_,
                                                 &breaklineMeshletRenderer_,
                                                 &horizonEnvelopeRenderer_,
                                                 &dynamicVoxelRenderer_,
                                                 &volumetricPlumeRenderer_,
                                                 &explorer,
                                                 &preparedFrame.explorerView,
                                                 relief,
                                                 &preparedFrame.surfaceUniforms,
                                                 activeWorkQueue,
                                                 radiusMeters,
                                                 &options};
    if (!uploadPlanetSurfaceFrameResources(uploadInputs, staticUploadRequired, dynamicUploadRequired,
                                           clockAndExposure_.lastUploadedGeometryBytes,
                                           &clockAndExposure_.lastGpuUploadMilliseconds)) {
        finishSubmission(false);
        return false;
    }
    const PlanetSurfacePassInputs passInputs{graphicsDevice_,
                                             commands,
                                             colorTarget,
                                             depthTarget,
                                             swapchainFormat_,
                                             surfacePipeline_,
                                             sdrSurfacePipeline_,
                                             &skyRenderer_,
                                             indices_,
                                             &staticBuffer_,
                                             &dynamicBuffer_,
                                             &surfaceClipmap_,
                                             &skyTextures,
                                             &volumetricCloudNoise_,
                                             &oceanWaveFieldTextures_,
                                             &atmosphereLookupTextures_,
                                             &surfaceDetailTextures_,
                                             &waterSurfaceRenderer_,
                                             &dynamicVoxelRenderer_,
                                             &volumetricTerrainRenderer_,
                                             &breaklineMeshletRenderer_,
                                             &horizonEnvelopeRenderer_,
                                             &volumetricPlumeRenderer_,
                                             &cascadeShadowRenderer_,
                                             &screenSpaceOcclusion_,
                                             &hdrBloom_,
                                             &preparedFrame,
                                             relief,
                                             &options};
    if (!recordPlanetSurfaceRenderPasses(passInputs)) {
        finishSubmission(false);
        return false;
    }

    if (staticUploadRequired) {
        captureCachedSurfaceEntrySignatures(geometryState_.resolvedStaticEntries,
                                            uploadState_.pendingUploadedStaticEntrySignatures,
                                            uploadState_.staticOpaqueRoofSuppressionMask);
        uploadState_.pendingUploadedStaticEpoch = chunkCache_.cacheEpoch();
        uploadState_.hasPendingStaticUpload = true;
    }
    if (dynamicUploadRequired) {
        captureCachedSurfaceEntrySignatures(geometryState_.resolvedDynamicEntries,
                                            uploadState_.pendingUploadedDynamicEntrySignatures,
                                            uploadState_.dynamicOpaqueRoofSuppressionMask);
        uploadState_.hasPendingDynamicUpload = true;
    }
    clockAndExposure_.lastGpuEncodeMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - gpuEncodeStarted).count();
    return true;
}

void PlanetSurfaceRenderer::finishSubmission(bool wasSubmitted) noexcept {
    finalizePendingSurfaceUploadState(
        wasSubmitted, uploadState_.hasPendingStaticUpload, uploadState_.hasPendingDynamicUpload,
        uploadState_.hasUploadedStaticBuffer, uploadState_.hasUploadedDynamicBuffer,
        uploadState_.lastUploadedStaticEpoch, uploadState_.pendingUploadedStaticEpoch,
        uploadState_.lastUploadedStaticEntrySignatures, uploadState_.pendingUploadedStaticEntrySignatures,
        uploadState_.lastUploadedDynamicEntrySignatures, uploadState_.pendingUploadedDynamicEntrySignatures);
    finishSurfaceGeometryGpuBufferSubmission(staticBuffer_, wasSubmitted);
    finishSurfaceGeometryGpuBufferSubmission(dynamicBuffer_, wasSubmitted);
    volumetricTerrainRenderer_.finishSubmission(wasSubmitted);
    breaklineMeshletRenderer_.finishSubmission(wasSubmitted);
    horizonEnvelopeRenderer_.finishSubmission(wasSubmitted);
    surfaceClipmap_.finishSubmission(wasSubmitted);
    oceanWaveFieldTextures_.finishSubmission(wasSubmitted);
    atmosphereLookupTextures_.finishSubmission(wasSubmitted);
    waterSurfaceRenderer_.finishSubmission(wasSubmitted);
    dynamicVoxelRenderer_.finishSubmission(wasSubmitted);
    cascadeShadowRenderer_.finishSubmission(wasSubmitted);
}

} // namespace derivean::render::world
