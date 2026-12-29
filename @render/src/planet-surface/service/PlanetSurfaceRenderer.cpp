#include "planet-surface/service/PlanetSurfaceRenderer.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "planet-surface/fn/PreparePlanetSurfaceFrame.hpp"
#include "planet-surface/fn/RecordPlanetSurfaceRenderPass.hpp"
#include "world/fn/PhysicalCameraExposure.hpp"

#include <chrono>
#include <utility>

namespace derivean::render::world {

using namespace engine::surfaceExplorer;

PlanetSurfaceRenderer::~PlanetSurfaceRenderer() {
    release();
}

void PlanetSurfaceRenderer::releaseSurfaceResources() noexcept {
    atmosphereLookupTextures_.release();
    skyRenderer_.release();
    oceanWaveFieldTextures_.release();
    volumetricCloudNoise_.release();
    volumetricPlumeRenderer_.release();
    dynamicVoxelRenderer_.release();
    tileFluidRenderer_.release();
    horizonEnvelopeRenderer_.release();
    breaklineMeshletRenderer_.release();
    volumetricTerrainRenderer_.release();
    screenSpaceOcclusion_.release();
    cascadeShadowRenderer_.release();
    surfaceClipmap_.release();
    surfaceResourcesInitialized_ = false;
}

void PlanetSurfaceRenderer::release() noexcept {
    releaseSurfaceResources();
    hdrBloom_.release();
    graphicsDevice_ = nullptr;
    device_ = nullptr;
    cullingCache_ = {};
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
    // Initialize only orbital/shared HDR bloom upfront so clicking Play into orbital globe never stalls on 3D surface
    // PSO compilation or 3D volumetric cloud noise synthesis; 3D surface sub-renderers initialize lazily on landing.
    if (!hdrBloom_.initialize(graphicsDevice)) {
        release();
        return false;
    }
    return true;
}

bool PlanetSurfaceRenderer::ensureSurfaceResourcesInitialized() {
    if (surfaceResourcesInitialized_) {
        return true;
    }
    if (graphicsDevice_ == nullptr || device_ == nullptr) {
        return SDL_SetError("PlanetSurfaceRenderer surface initialization requires an initialized graphics device");
    }
    if (!sharedWorkQueue_ && !workQueue_) {
        workQueue_ = createPlanetSurfaceWorkQueue();
    }
    core::WorkQueue* const activeWorkQueue = sharedWorkQueue_ ? sharedWorkQueue_.get() : workQueue_.get();
    const device::GraphicsDevice& graphicsDevice = *graphicsDevice_;
    if (!skyRenderer_.initialize(graphicsDevice) || !surfaceClipmap_.initialize(graphicsDevice) ||
        !cascadeShadowRenderer_.initialize(graphicsDevice) || !screenSpaceOcclusion_.initialize(graphicsDevice) ||
        !volumetricTerrainRenderer_.initialize(graphicsDevice) ||
        !breaklineMeshletRenderer_.initialize(graphicsDevice) || !horizonEnvelopeRenderer_.initialize(graphicsDevice) ||
        !tileFluidRenderer_.initialize(graphicsDevice) || !dynamicVoxelRenderer_.initialize(graphicsDevice) ||
        !volumetricPlumeRenderer_.initialize(graphicsDevice) ||
        !volumetricCloudNoise_.initialize(device_, activeWorkQueue) || !oceanWaveFieldTextures_.initialize(device_) ||
        !atmosphereLookupTextures_.initialize(graphicsDevice)) {
        releaseSurfaceResources();
        return false;
    }
    surfaceResourcesInitialized_ = true;
    return true;
}

bool PlanetSurfaceRenderer::draw(SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget,
                                 SDL_GPUTexture* depthTarget, const SpaceSkyTextures& skyTextures,
                                 const SurfaceExplorer& explorer, const SurfaceChunkStream& stream, double radiusMeters,
                                 float aspectRatio, const SpaceSkyLayout& skyLayout, const SurfaceRelief* relief,
                                 const PlanetSurfaceDrawOptions& options) {
    if (device_ == nullptr || colorTarget == nullptr || depthTarget == nullptr) {
        return false;
    }
    if (!ensureSurfaceResourcesInitialized()) {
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

    const auto gpuEncodeStarted = std::chrono::steady_clock::now();
    clockAndExposure_.lastUploadedGeometryBytes = 0U;
    const PlanetSurfaceUploadInputs uploadInputs{
        .device = device_,
        .commandBuffer = commands,
        .stream = &stream,
        .geometryState = &geometryState_,
        .landingGeneration = clockAndExposure_.currentLandingGeneration,
        .allowProgressiveChunkStreaming = options.allowProgressiveChunkStreaming,
        .volumetricTerrainRenderer = &volumetricTerrainRenderer_,
        .breaklineMeshletRenderer = &breaklineMeshletRenderer_,
        .horizonEnvelopeRenderer = &horizonEnvelopeRenderer_,
        .tileFluidRenderer = &tileFluidRenderer_,
        .dynamicVoxelRenderer = &dynamicVoxelRenderer_,
        .volumetricPlumeRenderer = &volumetricPlumeRenderer_,
        .explorer = &explorer,
        .explorerView = &preparedFrame.explorerView,
        .relief = relief,
        .surfaceUniforms = &preparedFrame.surfaceUniforms,
        .oceanWaveFieldSnapshot = &preparedFrame.oceanWaveFieldSnapshot,
        .workQueue = activeWorkQueue,
        .radiusMeters = radiusMeters,
        .drawOptions = &options,
    };
    if (!uploadPlanetSurfaceFrameResources(uploadInputs, clockAndExposure_.lastUploadedGeometryBytes,
                                           &clockAndExposure_.lastGpuUploadMilliseconds)) {
        finishSubmission(false);
        return false;
    }

    const PlanetSurfacePassInputs passInputs{
        .graphicsDevice = graphicsDevice_,
        .commandBuffer = commands,
        .colorTarget = colorTarget,
        .depthTarget = depthTarget,
        .swapchainFormat = swapchainFormat_,
        .skyRenderer = &skyRenderer_,
        .surfaceClipmap = &surfaceClipmap_,
        .skyTextures = &skyTextures,
        .volumetricCloudNoise = &volumetricCloudNoise_,
        .oceanWaveFieldTextures = &oceanWaveFieldTextures_,
        .atmosphereLookupTextures = &atmosphereLookupTextures_,
        .dynamicVoxelRenderer = &dynamicVoxelRenderer_,
        .volumetricTerrainRenderer = &volumetricTerrainRenderer_,
        .breaklineMeshletRenderer = &breaklineMeshletRenderer_,
        .horizonEnvelopeRenderer = &horizonEnvelopeRenderer_,
        .tileFluidRenderer = &tileFluidRenderer_,
        .volumetricPlumeRenderer = &volumetricPlumeRenderer_,
        .cascadeShadowRenderer = &cascadeShadowRenderer_,
        .screenSpaceOcclusion = &screenSpaceOcclusion_,
        .hdrBloomPostProcess = &hdrBloom_,
        .preparedFrame = &preparedFrame,
        .relief = relief,
        .drawOptions = &options,
    };
    if (!recordPlanetSurfaceRenderPasses(passInputs)) {
        finishSubmission(false);
        return false;
    }

    clockAndExposure_.pendingLandingGeneration = clockAndExposure_.currentLandingGeneration;
    clockAndExposure_.hasPendingLandingGeneration = true;
    clockAndExposure_.lastGpuEncodeMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - gpuEncodeStarted).count();
    return true;
}

void PlanetSurfaceRenderer::finishSubmission(bool wasSubmitted) noexcept {
    if (wasSubmitted && clockAndExposure_.hasPendingLandingGeneration) {
        clockAndExposure_.committedLandingGeneration = clockAndExposure_.pendingLandingGeneration;
        clockAndExposure_.hasCommittedLandingGeneration = true;
    }
    clockAndExposure_.hasPendingLandingGeneration = false;
    if (!surfaceResourcesInitialized_) {
        return;
    }
    volumetricTerrainRenderer_.finishSubmission(wasSubmitted);
    breaklineMeshletRenderer_.finishSubmission(wasSubmitted);
    horizonEnvelopeRenderer_.finishSubmission(wasSubmitted);
    tileFluidRenderer_.finishSubmission(wasSubmitted);
    surfaceClipmap_.finishSubmission(wasSubmitted);
    oceanWaveFieldTextures_.finishSubmission(wasSubmitted);
    atmosphereLookupTextures_.finishSubmission(wasSubmitted);
    dynamicVoxelRenderer_.finishSubmission(wasSubmitted);
    cascadeShadowRenderer_.finishSubmission(wasSubmitted);
}

} // namespace derivean::render::world
