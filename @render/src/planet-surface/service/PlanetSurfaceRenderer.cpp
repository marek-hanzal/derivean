// Cohesive RAII lifecycle, lazy GPU sub-renderer initialization, and frame submission coordinator for the planetary
// surface renderer (409 lines; single owner orchestrating LiveMesoSurfaceTilePool, SparseSignedDistanceRenderer,
// AdaptiveTerrainRenderer, AuroraAirglowRenderer, HorizonPanoramaRenderer, VirtualShadowMapRenderer, unified fluid,
// visibility, contact shadows, visibility bitmask AO, epipolar god rays, Temporal Super-Resolution, GPU-driven
// telemetry, and filmic post-process passes).
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"

#include "device/fn/GpuCommandCounters.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "planet-surface/fn/PreparePlanetSurfaceFrame.hpp"
#include "planet-surface/fn/ReadGpuDrivenSceneCounters.hpp"
#include "planet-surface/fn/RecordPlanetSurfaceRenderPass.hpp"
#include "world/fn/PhysicalCameraExposure.hpp"

#include <chrono>
#include <utility>

namespace derivean::render::world {
namespace {

[[nodiscard]] SDL_GPUComputePipeline* acquireCachedPlanetTerrainComputePipeline(
    void* context, const terrain::EmbeddedComputePipelineSpecification& specification) noexcept {
    if (context == nullptr) {
        return nullptr;
    }
    try {
        const auto* const graphicsDevice = static_cast<const device::GraphicsDevice*>(context);
        return graphicsDevice->acquireCachedTerrainComputePipeline(specification);
    } catch (...) {
        return nullptr;
    }
}

} // namespace

using namespace engine::surfaceExplorer;

PlanetSurfaceRenderer::~PlanetSurfaceRenderer() {
    release();
}

void PlanetSurfaceRenderer::releaseSurfaceResources() noexcept {
    filmicPostProcess_.detachExternalBloomMipZeroTexture();
    horizonPanoramaRenderer_.release();
    volumetricShadowMapRenderer_.release();
    volumetricCloudAdvectionGrid_.release();
    terrainBounceRadianceMap_.release();
    atmosphereLookupTextures_.release();
    auroraAirglowRenderer_.release();
    skyRenderer_.release();
    oceanWaveFieldTextures_.release();
    volumetricCloudNoise_.release();
    volumetricPlumeRenderer_.release();
    dynamicVoxelRenderer_.release();
    proceduralPbrTextureCache_.release();
    gpuSurfelRenderer_.release();
    unifiedFluidRenderer_.release();
    gpuFluidRenderer_.release();
    prismaticColumnMeshletRenderer_.release();
    adaptiveTerrainRenderer_.release();
    sparseSignedDistanceRenderer_.release();
    liveMesoSurfaceTilePool_.shutdown();
    virtualTerrainTexturingRenderer_.release();
    virtualShadowMapRenderer_.release();
    temporalSuperResolutionPass_.release();
    visibilityBufferRenderer_.release();
    visibilityBitmaskOcclusionRenderer_.release();
    radianceCascadesRenderer_.release();
    epipolarGodRaysRenderer_.release();
    volumetricFogRenderer_.release();
    contactShadowsRenderer_.release();
    surfaceClipmap_.release();
    transientResourcePool_.release();
    surfaceResourcesInitialized_ = false;
}

void PlanetSurfaceRenderer::release() noexcept {
    if (frameUploadEpochOpen_ && graphicsDevice_ != nullptr) {
        graphicsDevice_->finishFrameUploadSubmission(false);
        frameUploadEpochOpen_ = false;
    }
    releaseSurfaceResources();
    filmicPostProcess_.release();
    graphicsDevice_ = nullptr;
    device_ = nullptr;
    clockAndExposure_ = {};
    gpuDrivenTelemetry_ = {};
    clockAndExposure_.lastTargetCameraExposureScale = clockAndExposure_.lastCameraExposureScale =
        nominalCameraExposureScale;
}

bool PlanetSurfaceRenderer::synchronizeGpuDrivenTelemetry() noexcept {
    if (!surfaceResourcesInitialized_ || device_ == nullptr) {
        return false;
    }
    return readGpuDrivenSceneCounters(device_, adaptiveTerrainRenderer_, gpuFluidRenderer_, gpuDrivenTelemetry_);
}

bool PlanetSurfaceRenderer::initialize(const device::GraphicsDevice& graphicsDevice) {
    if (device_ != nullptr) {
        return true;
    }
    graphicsDevice_ = &graphicsDevice;
    device_ = graphicsDevice.deviceHandle();
    if (device_ == nullptr) {
        graphicsDevice_ = nullptr;
        return SDL_SetError("PlanetSurfaceRenderer requires an initialized graphics device");
    }
    // Initialize only orbital/shared filmic post-process upfront so clicking Play into orbital globe never stalls on
    // 3D surface PSO compilation or 3D volumetric cloud noise synthesis; 3D surface sub-renderers initialize lazily.
    if (!filmicPostProcess_.initialize(graphicsDevice)) {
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
    std::string liveMesoErrorMessage;
    if (!transientResourcePool_.initialize(device_) || !skyRenderer_.initialize(graphicsDevice) ||
        !auroraAirglowRenderer_.initialize(graphicsDevice) || !surfaceClipmap_.initialize(graphicsDevice) ||
        !visibilityBufferRenderer_.initialize(graphicsDevice) ||
        !virtualShadowMapRenderer_.initialize(graphicsDevice) ||
        !virtualTerrainTexturingRenderer_.initialize(graphicsDevice) ||
        !contactShadowsRenderer_.initialize(graphicsDevice) ||
        !visibilityBitmaskOcclusionRenderer_.initialize(graphicsDevice) ||
        !radianceCascadesRenderer_.initialize(graphicsDevice) || !epipolarGodRaysRenderer_.initialize(graphicsDevice) ||
        !volumetricFogRenderer_.initialize(graphicsDevice) ||
        !temporalSuperResolutionPass_.initialize(graphicsDevice) ||
        !liveMesoSurfaceTilePool_.initialize(device_, liveMesoErrorMessage, &acquireCachedPlanetTerrainComputePipeline,
                                             const_cast<void*>(static_cast<const void*>(graphicsDevice_))) ||
        !sparseSignedDistanceRenderer_.initialize(graphicsDevice) ||
        !adaptiveTerrainRenderer_.initialize(graphicsDevice) ||
        !prismaticColumnMeshletRenderer_.initialize(graphicsDevice) || !gpuFluidRenderer_.initialize(graphicsDevice) ||
        !unifiedFluidRenderer_.initialize(graphicsDevice) || !gpuSurfelRenderer_.initialize(graphicsDevice) ||
        !proceduralPbrTextureCache_.initialize(graphicsDevice) || !dynamicVoxelRenderer_.initialize(graphicsDevice) ||
        !volumetricPlumeRenderer_.initialize(graphicsDevice) ||
        !volumetricCloudNoise_.initialize(device_, activeWorkQueue) || !oceanWaveFieldTextures_.initialize(device_) ||
        !atmosphereLookupTextures_.initialize(graphicsDevice) ||
        !terrainBounceRadianceMap_.initialize(graphicsDevice) ||
        !volumetricCloudAdvectionGrid_.initialize(graphicsDevice) ||
        !volumetricShadowMapRenderer_.initialize(graphicsDevice) ||
        !horizonPanoramaRenderer_.initialize(graphicsDevice)) {
        releaseSurfaceResources();
        return false;
    }
    surfaceResourcesInitialized_ = true;
    return true;
}

bool PlanetSurfaceRenderer::draw(SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget,
                                 SDL_GPUTexture* depthTarget, const SpaceSkyTextures& skyTextures,
                                 const SurfaceExplorer& explorer, double radiusMeters, float aspectRatio,
                                 const SpaceSkyLayout& skyLayout, const SurfaceRelief* relief,
                                 const PlanetSurfaceDrawOptions& options) {
    if (graphicsDevice_ == nullptr || device_ == nullptr || colorTarget == nullptr || depthTarget == nullptr) {
        return false;
    }
    if (!ensureSurfaceResourcesInitialized()) {
        return false;
    }
    if (graphicsDevice_ != nullptr && !frameUploadEpochOpen_) {
        graphicsDevice_->beginFrameUploadEpoch();
        frameUploadEpochOpen_ = true;
    }
    core::WorkQueue* const activeWorkQueue = sharedWorkQueue_ ? sharedWorkQueue_.get() : workQueue_.get();
    PlanetSurfacePreparedFrame preparedFrame{};
    if (!preparePlanetSurfaceFrame(commands, explorer, radiusMeters, aspectRatio, skyLayout, relief, options,
                                   activeWorkQueue, oceanWaveFieldTextures_, clockAndExposure_, preparedFrame)) {
        finishSubmission(false);
        return false;
    }

    const auto gpuEncodeStarted = std::chrono::steady_clock::now();
    // 1. Update the unified 9-ring toroidal ColumnContextClipmap (0.5 m .. 1,048 km) & Band A Sparse SDF bricks FIRST
    // so GPU SurfaceLightingClipmap bake, Band B/C GPU Meshlets, GPU Fluid, and 3D Surfels share ONE truth!
    if (!sparseSignedDistanceRenderer_.prepareAndBakeFrame(
            commands, explorer, relief, radiusMeters, preparedFrame.surfaceUniforms, activeWorkQueue,
            options.allowProgressiveChunkStreaming, clockAndExposure_.currentLandingGeneration,
            &liveMesoSurfaceTilePool_)) {
        finishSubmission(false);
        return false;
    }
    if (sparseSignedDistanceRenderer_.lastMutatedSolidClipmapRingMask() != 0U &&
        !sparseSignedDistanceRenderer_.frameIdentityChangedThisFrame()) {
        virtualShadowMapRenderer_.invalidateWorldRegion(glm::vec3(preparedFrame.surfaceUniforms.eyeMetersAndRadius),
                                                        12000.0f);
    }
    if ((sparseSignedDistanceRenderer_.lastMutatedSolidClipmapRingMask() |
         sparseSignedDistanceRenderer_.lastDirtyFluidClipmapRingMask()) != 0U &&
        !sparseSignedDistanceRenderer_.frameIdentityChangedThisFrame()) {
        virtualTerrainTexturingRenderer_.invalidateWorldRegion(
            glm::vec3(preparedFrame.surfaceUniforms.eyeMetersAndRadius), 12000.0f);
    }

    // 2. Bake dirty SurfaceLightingClipmap rings directly on GPU from ColumnContextClipmap + compute weathering/haze.
    if (!updatePlanetSurfaceClipmapAndWeathering(commands, explorer, radiusMeters, relief, options,
                                                 sparseSignedDistanceRenderer_, surfaceClipmap_, clockAndExposure_,
                                                 preparedFrame)) {
        finishSubmission(false);
        return false;
    }

    // 2b. On-demand LRU procedural PBR texture cache bake (<= 0.5 ms per dirty slot, <= 64 MB VRAM).
    if (!proceduralPbrTextureCache_.prepareFrame(
            commands, explorer, radiusMeters, relief, preparedFrame.surfaceUniforms,
            options.allowProgressiveChunkStreaming,
            sparseSignedDistanceRenderer_.columnContextClipmapState().activeMatterClassMask)) {
        finishSubmission(false);
        return false;
    }

    // 2c. Resolve backing depth extent, linear HDR target, and active internal TSR/DRS viewport BEFORE GPU terrain
    // and fluid culling so previous-frame Hi-Z validation uses the exact active DRS internal viewport.
    PlanetSurfaceFrameTargetPlan frameTargetPlan{};
    if (!preparePlanetSurfaceFrameTargetPlan(graphicsDevice_, &filmicPostProcess_, &temporalSuperResolutionPass_,
                                             &sparseSignedDistanceRenderer_, preparedFrame, options, frameTargetPlan)) {
        finishSubmission(false);
        return false;
    }

    // 3. Synthesize dirty Band B/C GPU Terrain Meshlets, GPU Fluid Meshlets, Band A 3D Surfels, voxels & plumes.
    const terrain::meso_evolution::LiveMesoSurfaceTilePoolBindings liveMesoBindings =
        liveMesoSurfaceTilePool_.bindings();
    clockAndExposure_.lastUploadedGeometryBytes = 0U;
    const PlanetSurfaceUploadInputs uploadInputs{
        .device = device_,
        .commandBuffer = commands,
        .landingGeneration = clockAndExposure_.currentLandingGeneration,
        .allowProgressiveChunkStreaming = options.allowProgressiveChunkStreaming,
        .liveMesoTilePoolBindings = liveMesoBindings,
        .sparseSignedDistanceRenderer = &sparseSignedDistanceRenderer_,
        .adaptiveTerrainRenderer = &adaptiveTerrainRenderer_,
        .prismaticColumnMeshletRenderer = &prismaticColumnMeshletRenderer_,
        .gpuFluidRenderer = &gpuFluidRenderer_,
        .unifiedFluidRenderer = &unifiedFluidRenderer_,
        .gpuSurfelRenderer = &gpuSurfelRenderer_,
        .dynamicVoxelRenderer = &dynamicVoxelRenderer_,
        .volumetricPlumeRenderer = &volumetricPlumeRenderer_,
        .visibilityBufferRenderer = &visibilityBufferRenderer_,
        .explorer = &explorer,
        .explorerView = &preparedFrame.explorerView,
        .relief = relief,
        .surfaceUniforms = &preparedFrame.surfaceUniforms,
        .workQueue = activeWorkQueue,
        .radiusMeters = radiusMeters,
        .verticalFieldOfViewRadians = preparedFrame.verticalFieldOfViewRadians,
        .viewportHeightPixels =
            options.viewport
                ? static_cast<std::uint32_t>(std::max(options.viewport->h, 1))
                : (frameTargetPlan.depthTargetHeightPixels > 0U ? frameTargetPlan.depthTargetHeightPixels : 720U),
        .depthTargetWidthPixels = frameTargetPlan.depthTargetWidthPixels,
        .depthTargetHeightPixels = frameTargetPlan.depthTargetHeightPixels,
        .activeSceneViewport = frameTargetPlan.activeSceneViewport,
        .drawOptions = &options,
    };
    const auto drawEncodeStarted = std::chrono::steady_clock::now();
    const device::GpuCommandCounters countersBeforeDrawPasses = device::readCurrentThreadGpuCommandCounters();
    if (!uploadPlanetSurfaceFrameResources(uploadInputs, clockAndExposure_.lastUploadedGeometryBytes,
                                           &clockAndExposure_.lastGpuUploadMilliseconds)) {
        finishSubmission(false);
        return false;
    }

    // 4. Record visibility, Hi-Z build, visibility resolve, contact shadows, deferred shading, fluid, and filmic
    // resolve.
    const bool snapPostProcessExposure =
        (options.exposureAdaptationDeltaSeconds == 0.0f) || !clockAndExposure_.hasCommittedLandingGeneration ||
        (clockAndExposure_.committedLandingGeneration != clockAndExposure_.currentLandingGeneration);
    const SDL_GPUTextureFormat activeDestinationColorFormat =
        options.colorTargetFormatOverride != SDL_GPU_TEXTUREFORMAT_INVALID ? options.colorTargetFormatOverride
                                                                           : graphicsDevice_->swapchainFormat();
    const PlanetSurfacePassInputs passInputs{
        .graphicsDevice = graphicsDevice_,
        .commandBuffer = commands,
        .colorTarget = colorTarget,
        .depthTarget = depthTarget,
        .destinationColorFormat = activeDestinationColorFormat,
        .skyRenderer = &skyRenderer_,
        .auroraAirglowRenderer = &auroraAirglowRenderer_,
        .horizonPanoramaRenderer = &horizonPanoramaRenderer_,
        .surfaceClipmap = &surfaceClipmap_,
        .skyTextures = &skyTextures,
        .volumetricCloudNoise = &volumetricCloudNoise_,
        .oceanWaveFieldTextures = &oceanWaveFieldTextures_,
        .atmosphereLookupTextures = &atmosphereLookupTextures_,
        .terrainBounceRadianceMap = &terrainBounceRadianceMap_,
        .volumetricCloudAdvectionGrid = &volumetricCloudAdvectionGrid_,
        .volumetricShadowMapRenderer = &volumetricShadowMapRenderer_,
        .dynamicVoxelRenderer = &dynamicVoxelRenderer_,
        .adaptiveTerrainRenderer = &adaptiveTerrainRenderer_,
        .prismaticColumnMeshletRenderer = &prismaticColumnMeshletRenderer_,
        .gpuFluidRenderer = &gpuFluidRenderer_,
        .unifiedFluidRenderer = &unifiedFluidRenderer_,
        .gpuSurfelRenderer = &gpuSurfelRenderer_,
        .sparseSignedDistanceRenderer = &sparseSignedDistanceRenderer_,
        .liveMesoTilePoolBindings = liveMesoBindings,
        .proceduralPbrTextureCache = &proceduralPbrTextureCache_,
        .volumetricPlumeRenderer = &volumetricPlumeRenderer_,
        .visibilityBufferRenderer = &visibilityBufferRenderer_,
        .virtualShadowMapRenderer = &virtualShadowMapRenderer_,
        .virtualTerrainTexturingRenderer = &virtualTerrainTexturingRenderer_,
        .contactShadowsRenderer = &contactShadowsRenderer_,
        .visibilityBitmaskOcclusionRenderer = &visibilityBitmaskOcclusionRenderer_,
        .radianceCascadesRenderer = &radianceCascadesRenderer_,
        .epipolarGodRaysRenderer = &epipolarGodRaysRenderer_,
        .volumetricFogRenderer = &volumetricFogRenderer_,
        .temporalSuperResolutionPass = &temporalSuperResolutionPass_,
        .filmicPostProcess = &filmicPostProcess_,
        .transientResourcePool = &transientResourcePool_,
        .preparedFrame = &preparedFrame,
        .frameTargetPlan = &frameTargetPlan,
        .explorer = &explorer,
        .relief = relief,
        .drawOptions = &options,
        .snapPostProcessExposure = snapPostProcessExposure,
    };
    if (!recordPlanetSurfaceRenderPasses(passInputs)) {
        finishSubmission(false);
        return false;
    }
    const device::GpuCommandCounters countersAfterDrawPasses = device::readCurrentThreadGpuCommandCounters();
    gpuDrivenTelemetry_ = GpuDrivenSceneTelemetry{
        .cpuDrawEncodeMilliseconds =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - drawEncodeStarted).count(),
        .totalIndirectDrawCalls =
            countersAfterDrawPasses.indirectDrawCallCount - countersBeforeDrawPasses.indirectDrawCallCount,
        .totalDirectDrawCalls =
            countersAfterDrawPasses.directDrawCallCount - countersBeforeDrawPasses.directDrawCallCount,
        .totalIndirectComputeDispatches = countersAfterDrawPasses.indirectComputeDispatchCount -
                                          countersBeforeDrawPasses.indirectComputeDispatchCount,
        .activeTerrainLeafCount = gpuDrivenTelemetry_.activeTerrainLeafCount,
        .cameraVisibleTerrainLeafCount = gpuDrivenTelemetry_.cameraVisibleTerrainLeafCount,
        .hardwareRasterizedMeshletCount = gpuDrivenTelemetry_.hardwareRasterizedMeshletCount,
        .softwareRasterizedMeshletCount = gpuDrivenTelemetry_.softwareRasterizedMeshletCount,
        .hizCulledTerrainLeafCount = gpuDrivenTelemetry_.hizCulledTerrainLeafCount,
        .hizCulledFluidMeshletCount = gpuDrivenTelemetry_.hizCulledFluidMeshletCount,
        .usedPreviousFrameHiZForTerrain = adaptiveTerrainRenderer_.usedPreviousFrameHiZThisFrame(),
        .usedPreviousFrameHiZForOpaqueFluid = gpuFluidRenderer_.usedPreviousFrameHiZForOpaqueThisFrame(),
        .usedCurrentFrameHiZForTranslucentFluid = gpuFluidRenderer_.usedCurrentFrameHiZForTranslucentThisFrame(),
        .gpuCountersSynchronized = false,
    };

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
        if (frameUploadEpochOpen_ && graphicsDevice_ != nullptr) {
            graphicsDevice_->finishFrameUploadSubmission(wasSubmitted);
            frameUploadEpochOpen_ = false;
        }
        return;
    }
    adaptiveTerrainRenderer_.finishSubmission(wasSubmitted);
    prismaticColumnMeshletRenderer_.finishSubmission(wasSubmitted);
    gpuFluidRenderer_.finishSubmission(wasSubmitted);
    unifiedFluidRenderer_.finishSubmission(wasSubmitted);
    gpuSurfelRenderer_.finishSubmission(wasSubmitted);
    proceduralPbrTextureCache_.finishSubmission(wasSubmitted);
    liveMesoSurfaceTilePool_.finishSubmission(wasSubmitted);
    sparseSignedDistanceRenderer_.finishSubmission(wasSubmitted);
    surfaceClipmap_.finishSubmission(wasSubmitted);
    oceanWaveFieldTextures_.finishSubmission(wasSubmitted);
    atmosphereLookupTextures_.finishSubmission(wasSubmitted);
    auroraAirglowRenderer_.finishSubmission(wasSubmitted);
    terrainBounceRadianceMap_.finishSubmission(wasSubmitted);
    volumetricCloudAdvectionGrid_.finishSubmission(wasSubmitted);
    volumetricShadowMapRenderer_.finishSubmission(wasSubmitted);
    volumetricPlumeRenderer_.finishSubmission(wasSubmitted);
    skyRenderer_.finishSubmission(wasSubmitted);
    horizonPanoramaRenderer_.finishSubmission(wasSubmitted);
    dynamicVoxelRenderer_.finishSubmission(wasSubmitted);
    virtualShadowMapRenderer_.finishSubmission(wasSubmitted);
    virtualTerrainTexturingRenderer_.finishSubmission(wasSubmitted);
    visibilityBufferRenderer_.finishSubmission(wasSubmitted);
    visibilityBitmaskOcclusionRenderer_.finishSubmission(wasSubmitted);
    radianceCascadesRenderer_.finishSubmission(wasSubmitted);
    epipolarGodRaysRenderer_.finishSubmission(wasSubmitted);
    volumetricFogRenderer_.finishSubmission(wasSubmitted);
    temporalSuperResolutionPass_.finishSubmission(wasSubmitted);
    filmicPostProcess_.finishSubmission(wasSubmitted);
    if (frameUploadEpochOpen_ && graphicsDevice_ != nullptr) {
        graphicsDevice_->finishFrameUploadSubmission(wasSubmitted);
        frameUploadEpochOpen_ = false;
    }
}

} // namespace derivean::render::world
