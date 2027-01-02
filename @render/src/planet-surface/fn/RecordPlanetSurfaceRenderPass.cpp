// Cohesive pass-recording unit (1278 lines): sequences TSR/DRS frame planning, HDR target preparation, sky/atmosphere
// lookup & aurora/airglow updates, horizon panorama slice updates, internal-resolution visibility/Hi-Z passes, Virtual
// Shadow Maps, contact shadows/bent normals, Visibility Bitmask AO + micro-bounce, deferred shading, sky, horizon
// panorama composite, submerged caustics, translucent fluid, Layer C narrow-range fluid, underwater god rays,
// volumetric plumes, Yusov epipolar god rays, native-resolution TSR resolve + RCAS sharpening, and filmic
// post-processing.
#include "planet-surface/fn/RecordPlanetSurfaceRenderPass.hpp"

#include "aurora-airglow/service/AuroraAirglowRenderer.hpp"
#include "contact-shadows/service/ContactShadowsRenderer.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "epipolar-god-rays/service/EpipolarGodRaysRenderer.hpp"
#include "filmic-post-process/service/FilmicPostProcess.hpp"
#include "gpu-fluid/service/GpuFluidRenderer.hpp"
#include "horizon-panorama/service/HorizonPanoramaRenderer.hpp"
#include "planet-surface/constant/PlanetSurfaceCameraConstants.hpp"
#include "planet-surface/fn/BuildPlanetSurfaceRenderGraph.hpp"
#include "planet-surface/fn/BuildPlanetSurfaceUniforms.hpp"
#include "planet-surface/fn/RecordAsyncOverlappedSurfacePasses.hpp"
#include "planet-surface/fn/RecordSurfaceVisibilityPasses.hpp"
#include "planet-surface/schema/PlanetSurfacePreparedFrame.hpp"
#include "planet-surface/schema/PlanetSurfaceTransientResources.hpp"
#include "planet-surface/service/AtmosphereLookupTextures.hpp"
#include "planet-surface/service/DynamicSurfaceVoxelRenderer.hpp"
#include "planet-surface/service/OceanWaveFieldTextures.hpp"
#include "planet-surface/service/PlanetSurfaceSkyRenderer.hpp"
#include "planet-surface/service/VolumetricCloudNoiseTextures.hpp"
#include "planet-surface/service/VolumetricPlumeRenderer.hpp"
#include "procedural-pbr-cache/service/ProceduralPbrTextureCache.hpp"
#include "radiance-cascades/service/RadianceCascadesRenderer.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "surface-chart/constant/SurfaceChartResolution.hpp"
#include "surface-clipmap/service/SurfaceLightingClipmap.hpp"
#include "temporal-super-resolution/service/TemporalSuperResolutionPass.hpp"
#include "terrain-bounce/service/TerrainBounceRadianceMap.hpp"
#include "unified-fluid/service/UnifiedFluidPipelineRenderer.hpp"
#include "virtual-shadow-maps/service/VirtualShadowMapRenderer.hpp"
#include "virtual-terrain-texturing/service/VirtualTerrainTexturingRenderer.hpp"
#include "visibility-bitmask-occlusion/service/VisibilityBitmaskOcclusionRenderer.hpp"
#include "visibility-buffer/fn/BuildVisibilityCameraFrameUniforms.hpp"
#include "visibility-buffer/service/VisibilityBufferRenderer.hpp"
#include "volumetric-clouds/service/VolumetricCloudAdvectionGrid.hpp"
#include "volumetric-fog/fn/BuildVolumetricFogUniforms.hpp"
#include "volumetric-fog/service/VolumetricFogRenderer.hpp"
#include "volumetric-shadows/service/VolumetricShadowMapRenderer.hpp"

#include <cstdint>
#include <glm/geometric.hpp>

namespace derivean::render::world {
namespace {

[[nodiscard]] bool resolveDepthTargetExtent(const device::GraphicsDevice* graphicsDevice,
                                            const PlanetSurfaceDrawOptions& options, std::uint32_t& depthWidthPixelsOut,
                                            std::uint32_t& depthHeightPixelsOut) noexcept {
    depthWidthPixelsOut = options.depthTargetWidthPixels > 0U
                              ? options.depthTargetWidthPixels
                              : (graphicsDevice != nullptr ? graphicsDevice->depthWidthPixels() : 0U);
    depthHeightPixelsOut = options.depthTargetHeightPixels > 0U
                               ? options.depthTargetHeightPixels
                               : (graphicsDevice != nullptr ? graphicsDevice->depthHeightPixels() : 0U);
    if ((depthWidthPixelsOut == 0U || depthHeightPixelsOut == 0U) && options.viewport && options.viewport->w > 0 &&
        options.viewport->h > 0) {
        depthWidthPixelsOut = static_cast<std::uint32_t>(std::max(options.viewport->x, 0) + options.viewport->w);
        depthHeightPixelsOut = static_cast<std::uint32_t>(std::max(options.viewport->y, 0) + options.viewport->h);
    }
    return graphicsDevice != nullptr && depthWidthPixelsOut > 0U && depthHeightPixelsOut > 0U;
}

[[nodiscard]] bool selectFastFroxelDeferredShadingPipeline(
    const PlanetSurfacePassInputs& inputs, const PlanetSurfacePreparedFrame& preparedFrame,
    const PlanetSurfaceUniforms& surfaceUniforms, const AtmosphereLookupSamplingUniforms& resolvedLookup) noexcept {
    if (surfaceUniforms.regionalGeometry.y != 0U) {
        return false;
    }
    if (inputs.gpuFluidRenderer != nullptr && inputs.gpuFluidRenderer->hasDrawableOpaqueFluid()) {
        return false;
    }
    if (surfaceUniforms.regionalGeometry.w == 0U &&
        (inputs.proceduralPbrTextureCache == nullptr ||
         inputs.proceduralPbrTextureCache->cacheUniforms().cacheStatusAndCounts.x == 0U)) {
        return false;
    }
    const bool airlessWorld = surfaceUniforms.solarIrradianceAndLightingOptions.z <= 0.0f;
    if (airlessWorld) {
        return true;
    }
    // Use the specialized FastFroxel PSO (zero OpaqueFluid, Eclipse, or 3D foreground cloud raymarch code linked)
    // whenever froxel + transmittance lookups are active and the observer is below the cloud deck and stratospheric
    // altitudes (distant horizon beyond froxel range uses exact C^1 Beer-Lambert tail extrapolation).
    const bool lookupsReady =
        resolvedLookup.aerialRangeAndLookupFlags.z > 0.5f && resolvedLookup.aerialRangeAndLookupFlags.w > 0.5f;
    if (!lookupsReady) {
        return false;
    }
    const float planetRadiusMeters = std::max(surfaceUniforms.eyeMetersAndRadius.w, 1.0f);
    const float observerAltitudeMeters =
        std::max(0.0f, glm::length(glm::vec3(surfaceUniforms.localObserverAndSolarRadiusRadians)) - planetRadiusMeters);
    if (observerAltitudeMeters >= 12000.0f) {
        return false;
    }
    const float cloudBaseMeters = surfaceUniforms.atmosphericOptics.cloudDeckAltitudeCoverageAndExtinction.x;
    const float cloudCoverage = surfaceUniforms.atmosphericOptics.cloudDeckAltitudeCoverageAndExtinction.z;
    // Route to exact per-pixel depth-clipped 3D foreground clouds whenever either the camera OR tall alpine relief
    // peaks approach or pierce the cloud deck, eliminating coarse 64x36x32 froxel horizontal planes across summits.
    const bool observerOrTerrainNearOrAboveCloudBase =
        cloudCoverage > 1.0e-4f &&
        (observerAltitudeMeters > (cloudBaseMeters - 850.0f) ||
         preparedFrame.highestReliefElevationMeters > (static_cast<double>(cloudBaseMeters) - 300.0));
    const float cirrusAltitudeMeters =
        surfaceUniforms.atmosphericOptics.highCirrusAltitudeOpticalDepthCoverageAndAsymmetry.x;
    const float cirrusCoverage = surfaceUniforms.atmosphericOptics.highCirrusAltitudeOpticalDepthCoverageAndAsymmetry.z;
    const bool observerAboveCirrus =
        cirrusCoverage > 1.0e-4f && observerAltitudeMeters > (cirrusAltitudeMeters - 200.0f);
    return !observerOrTerrainNearOrAboveCloudBase && !observerAboveCirrus;
}

[[nodiscard]] SurfaceFrameIdentity resolveTemporalSurfaceFrameIdentity(
    const sparseSdf::SparseSignedDistanceRenderer* sparseSignedDistanceRenderer,
    const PlanetSurfacePreparedFrame& preparedFrame, const PlanetSurfaceUniforms& surfaceUniforms) noexcept {
    if (sparseSignedDistanceRenderer != nullptr) {
        const SurfaceFrameIdentity& activeIdentity = sparseSignedDistanceRenderer->activeFrameIdentity();
        if (activeIdentity.initialized) {
            return activeIdentity;
        }
    }
    return SurfaceFrameIdentity{
        .initialized = true,
        .planetSeed = preparedFrame.planetSeed,
        .sourceRunIdentity = preparedFrame.sourceRunIdentity,
        .sourceMatterRevision = preparedFrame.sourceMatterRevision,
        .liveOverlayRevision = preparedFrame.reliefBaseRevision,
        .landingGeneration = preparedFrame.landingGeneration,
        .chartEastAxis = preparedFrame.chartEastAxis,
        .chartUpAxis = preparedFrame.chartUpAxis,
        .chartSouthAxis = preparedFrame.chartSouthAxis,
        .surfaceGridOriginCells = {surfaceUniforms.surfaceGrid.x, surfaceUniforms.surfaceGrid.y},
        .planetRadiusMeters = preparedFrame.planetRadiusMeters,
    };
}

} // namespace

bool preparePlanetSurfaceFrameTargetPlan(
    const device::GraphicsDevice* graphicsDevice, filmicPostProcess::FilmicPostProcess* filmicPostProcess,
    temporalSuperResolution::TemporalSuperResolutionPass* temporalSuperResolutionPass,
    const sparseSdf::SparseSignedDistanceRenderer* sparseSignedDistanceRenderer,
    const PlanetSurfacePreparedFrame& preparedFrame, const PlanetSurfaceDrawOptions& options,
    PlanetSurfaceFrameTargetPlan& frameTargetPlanOut) noexcept {
    frameTargetPlanOut = {};
    std::uint32_t resolvedDepthWidthPixels = 0U;
    std::uint32_t resolvedDepthHeightPixels = 0U;
    const bool hdrTargetEligible =
        resolveDepthTargetExtent(graphicsDevice, options, resolvedDepthWidthPixels, resolvedDepthHeightPixels);
    SDL_GPUTexture* hdrSceneTarget =
        (hdrTargetEligible && filmicPostProcess != nullptr)
            ? filmicPostProcess->prepareSceneTarget(resolvedDepthWidthPixels, resolvedDepthHeightPixels, nullptr, true)
            : nullptr;
    const bool useLinearHdrPipeline = hdrSceneTarget != nullptr;
    const float farPlaneMeters = 4.0f * static_cast<float>(engine::surfaceExplorer::outerSurfaceChartExtentMeters);

    temporalSuperResolution::TemporalSuperResolutionFramePlan temporalFramePlan{};
    if (useLinearHdrPipeline && temporalSuperResolutionPass != nullptr &&
        temporalSuperResolutionPass->isInitialized()) {
        const temporalSuperResolution::TemporalSuperResolutionFrameRequest temporalRequest{
            .backingWidthPixels = resolvedDepthWidthPixels,
            .backingHeightPixels = resolvedDepthHeightPixels,
            .internalSceneColorFormat = filmicPostProcess->hdrSceneFormat(),
            .displayViewport = options.viewport,
            .unjitteredViewProjection = preparedFrame.surfaceUniforms.viewProjection,
            .eyeProjectedMeters = glm::vec3(preparedFrame.surfaceUniforms.eyeMetersAndRadius),
            .cameraLookUnit = glm::normalize(glm::vec3(preparedFrame.explorerView.look)),
            .cameraRightUnit = glm::normalize(glm::vec3(preparedFrame.explorerView.right)),
            .cameraUpUnit = glm::normalize(glm::vec3(preparedFrame.cameraViewUp)),
            .sunDirectionWorldUnit = glm::vec3(preparedFrame.sunDirectionWorldUnit),
            .verticalFieldOfViewRadians = preparedFrame.verticalFieldOfViewRadians,
            .aspectRatio = preparedFrame.aspectRatio,
            .nearPlaneMeters = planetSurfaceCameraNearPlaneMeters,
            .farPlaneMeters = farPlaneMeters,
            .surfaceFrameIdentity = resolveTemporalSurfaceFrameIdentity(sparseSignedDistanceRenderer, preparedFrame,
                                                                        preparedFrame.surfaceUniforms),
            .flashlightMode = options.flashlightMode,
            .clayGeometryMode = options.clayGeometryMode,
            .settings = options.temporalSuperResolution,
            .observedGpuFrameMilliseconds = options.observedGpuFrameMilliseconds,
        };
        if (!temporalSuperResolutionPass->prepareFrame(temporalRequest, temporalFramePlan)) {
            return false;
        }
    }
    const bool useTemporalSuperResolution =
        useLinearHdrPipeline && temporalFramePlan.active && temporalFramePlan.internalSceneColorTarget != nullptr;
    frameTargetPlanOut = PlanetSurfaceFrameTargetPlan{
        .depthTargetWidthPixels = resolvedDepthWidthPixels,
        .depthTargetHeightPixels = resolvedDepthHeightPixels,
        .hdrSceneTarget = hdrSceneTarget,
        .useLinearHdrPipeline = useLinearHdrPipeline,
        .useTemporalSuperResolution = useTemporalSuperResolution,
        .activeSceneViewport =
            useTemporalSuperResolution ? std::optional<SDL_Rect>{temporalFramePlan.internalViewport} : options.viewport,
        .temporalFramePlan = temporalFramePlan,
    };
    return true;
}

bool recordPlanetSurfaceRenderPasses(const PlanetSurfacePassInputs& inputs) noexcept {
    const PlanetSurfaceDrawOptions& options = *inputs.drawOptions;
    const PlanetSurfacePreparedFrame& preparedFrame = *inputs.preparedFrame;
    PlanetSurfaceFrameTargetPlan localFrameTargetPlan{};
    const PlanetSurfaceFrameTargetPlan* targetPlanPointer = inputs.frameTargetPlan;
    if (targetPlanPointer == nullptr) {
        if (!preparePlanetSurfaceFrameTargetPlan(
                inputs.graphicsDevice, inputs.filmicPostProcess, inputs.temporalSuperResolutionPass,
                inputs.sparseSignedDistanceRenderer, preparedFrame, options, localFrameTargetPlan)) {
            return false;
        }
        targetPlanPointer = &localFrameTargetPlan;
    }
    const PlanetSurfaceFrameTargetPlan& targetPlan = *targetPlanPointer;
    const SDL_GPUTextureFormat activeDestinationColorFormat =
        inputs.destinationColorFormat != SDL_GPU_TEXTUREFORMAT_INVALID
            ? inputs.destinationColorFormat
            : (inputs.graphicsDevice != nullptr ? inputs.graphicsDevice->swapchainFormat()
                                                : SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM);
    const std::uint32_t resolvedDepthWidthPixels = targetPlan.depthTargetWidthPixels;
    const std::uint32_t resolvedDepthHeightPixels = targetPlan.depthTargetHeightPixels;
    SDL_GPUTexture* hdrSceneTarget = targetPlan.hdrSceneTarget;
    const bool useLinearHdrPipeline = targetPlan.useLinearHdrPipeline;
    const bool useTemporalSuperResolution = targetPlan.useTemporalSuperResolution;
    const std::optional<SDL_Rect>& activeSceneViewport = targetPlan.activeSceneViewport;
    const temporalSuperResolution::TemporalSuperResolutionFramePlan& temporalFramePlan = targetPlan.temporalFramePlan;

    PlanetSurfaceUniforms surfaceUniforms = preparedFrame.surfaceUniforms;
    PlanetSurfaceSkyUniforms skyUniforms = preparedFrame.skyUniforms;
    if (useLinearHdrPipeline) {
        surfaceUniforms.linearHdrOutput = 1.0f;
        skyUniforms.atmosphericShellParameters.w = 1.0f;
    }
    const float farPlaneMeters = 4.0f * static_cast<float>(engine::surfaceExplorer::outerSurfaceChartExtentMeters);
    SDL_GPUTexture* activeSceneColorTarget = useTemporalSuperResolution
                                                 ? temporalFramePlan.internalSceneColorTarget
                                                 : (useLinearHdrPipeline ? hdrSceneTarget : inputs.colorTarget);
    const PlanetSurfaceUniforms unjitteredSurfaceUniforms = surfaceUniforms;
    if (useTemporalSuperResolution) {
        surfaceUniforms.viewProjection = temporalFramePlan.jitteredViewProjection;
    }

    const bool hasCustomDisplayViewport = options.viewport && options.viewport->w > 0 && options.viewport->h > 0;
    const bool hasResolvedDepthExtent = resolvedDepthWidthPixels > 0U && resolvedDepthHeightPixels > 0U;
    // Keep the half-resolution atmospheric sky layer anchored to display dimensions (capped at 540p) so DRS scale
    // transitions cause zero sky texture reallocations while PlanetSurfaceSky composites cleanly at any viewport size.
    const std::uint32_t skyViewportWidthPixels = hasCustomDisplayViewport
                                                     ? static_cast<std::uint32_t>(options.viewport->w)
                                                     : (hasResolvedDepthExtent ? resolvedDepthWidthPixels : 0U);
    const std::uint32_t skyViewportHeightPixels = hasCustomDisplayViewport
                                                      ? static_cast<std::uint32_t>(options.viewport->h)
                                                      : (hasResolvedDepthExtent ? resolvedDepthHeightPixels : 0U);
    const bool hasOpaqueTerrain =
        inputs.adaptiveTerrainRenderer != nullptr && inputs.adaptiveTerrainRenderer->isReadyForCurrentFrame();
    const bool hasOpaqueFluid = inputs.gpuFluidRenderer != nullptr && inputs.gpuFluidRenderer->hasDrawableOpaqueFluid();
    const bool hasTranslucentFluid = inputs.gpuFluidRenderer != nullptr && inputs.adaptiveTerrainRenderer != nullptr &&
                                     inputs.adaptiveTerrainRenderer->staticPatchIndexBuffer() != nullptr &&
                                     inputs.atmosphereLookupTextures != nullptr &&
                                     inputs.gpuFluidRenderer->hasDrawableTranslucentFluid();
    const bool hasDynamicVoxels =
        inputs.dynamicVoxelRenderer != nullptr && inputs.dynamicVoxelRenderer->uploadedInstanceCount() != 0U;
    const bool hasAnyTerrainGeometry = hasOpaqueTerrain || hasOpaqueFluid || hasTranslucentFluid || hasDynamicVoxels;
    const bool hasAtmosphere = skyUniforms.atmosphericShellParameters.x > 0.0f;
    const auto [skyLayerWidthPixels, skyLayerHeightPixels] =
        (skyViewportWidthPixels > 0U && skyViewportHeightPixels > 0U)
            ? resolveSkyAtmosphereLayerDimensions(skyViewportWidthPixels, skyViewportHeightPixels)
            : std::pair<std::uint32_t, std::uint32_t>{0U, 0U};

    // Ensure persistent full-resolution visibility core buffers exist before compiling the RenderGraph so the
    // transient SoftwareVisibilityBuffer (passes 4..6, 8 B/px) aliases onto ResolvedSurfaceBuffer (passes 8..20,
    // 32 B/px) on frame 0 with 0.00 MiB extra VRAM and strictly 1 allocation event across DRS scale changes.
    SDL_GPUBuffer* importedResolvedSurfaceBuffer = nullptr;
    if (hasResolvedDepthExtent && inputs.visibilityBufferRenderer != nullptr) {
        if (!inputs.visibilityBufferRenderer->ensurePersistentCoreBuffers(resolvedDepthWidthPixels,
                                                                          resolvedDepthHeightPixels)) {
            return false;
        }
        importedResolvedSurfaceBuffer = inputs.visibilityBufferRenderer->resources().resolvedSurfaceBuffer;
    }

    const bool asyncComputeOverlapEnabled = options.asyncComputeOverlapEnabled;
    const bool useAuxiliaryAsyncCommandBuffer =
        asyncComputeOverlapEnabled && options.enableAuxiliaryAsyncComputeCommandBuffer &&
        inputs.graphicsDevice != nullptr && inputs.graphicsDevice->deviceHandle() != nullptr;

    // Compile and resolve the DRS-invariant Frostbite FrameGraph transient resource pool once per backing topology
    // (strictly 0 per-frame allocations at steady state and across DRS scale changes).
    PlanetSurfaceTransientHandles transientHandles{};
    if (hasResolvedDepthExtent && inputs.transientResourcePool != nullptr && inputs.depthTarget != nullptr) {
        const PlanetSurfaceRenderGraphTopologyInputs topologyInputs{
            .backingWidthPixels = resolvedDepthWidthPixels,
            .backingHeightPixels = resolvedDepthHeightPixels,
            .skyLayerWidthPixels = skyLayerWidthPixels,
            .skyLayerHeightPixels = skyLayerHeightPixels,
            .hasAtmosphere = hasAtmosphere,
            .useLinearHdrPipeline = useLinearHdrPipeline,
            .useTemporalSuperResolution = useTemporalSuperResolution,
            .hdrSceneSupportsComputeStorageWrite =
                inputs.filmicPostProcess != nullptr && inputs.filmicPostProcess->hdrSceneSupportsComputeStorageWrite(),
            .hasResolvedSurfaceBuffer = importedResolvedSurfaceBuffer != nullptr,
            .enableAliasing = options.enableRenderGraphTransientAliasing,
            .enableAsyncComputeOverlap = asyncComputeOverlapEnabled,
            .enableAuxiliaryAsyncCommandBuffer = useAuxiliaryAsyncCommandBuffer,
        };
        if (!preparePlanetSurfaceTransientPoolHandles(*inputs.transientResourcePool, topologyInputs, inputs.depthTarget,
                                                      hdrSceneTarget, importedResolvedSurfaceBuffer,
                                                      transientHandles)) {
            return false;
        }
    }
    if (useLinearHdrPipeline && inputs.filmicPostProcess != nullptr &&
        !inputs.filmicPostProcess->bindExternalBloomMipZeroTexture(transientHandles.filmicBloomMipZeroTexture)) {
        return false;
    }

    const bool hasOpaqueGeometry = hasOpaqueTerrain || hasOpaqueFluid || hasDynamicVoxels;
    const bool visibilityPipelineWillRun =
        hasOpaqueGeometry && hasResolvedDepthExtent && inputs.visibilityBufferRenderer != nullptr;
    bool aerialFroxelsDeferredToWaveFour = false;
    bool horizonPanoramaDeferredToVisibilityWave = false;
    bool skyAtmosphereLayerRecorded = false;
    bool auroraAirglowRecorded = false;

    const bool surfaceClipmapHasPendingGpuUpdate =
        inputs.surfaceClipmap != nullptr && inputs.surfaceClipmap->hasPendingGpuUpdate();
    const bool runWaveZeroOnAuxiliaryCommandBuffer =
        useAuxiliaryAsyncCommandBuffer && !surfaceClipmapHasPendingGpuUpdate;
    const auto recordVolumetricCloudPrepasses = [&](SDL_GPUCommandBuffer* targetCommands) noexcept -> bool {
        if (inputs.terrainBounceRadianceMap != nullptr &&
            !inputs.terrainBounceRadianceMap->update(targetCommands, preparedFrame, inputs.surfaceClipmap,
                                                     inputs.volumetricPlumeRenderer)) {
            return false;
        }
        if (inputs.volumetricCloudAdvectionGrid != nullptr &&
            !inputs.volumetricCloudAdvectionGrid->step(targetCommands, preparedFrame, inputs.surfaceClipmap,
                                                       inputs.volumetricPlumeRenderer,
                                                       options.volumetricCloudImpulses)) {
            return false;
        }
        if (inputs.volumetricShadowMapRenderer != nullptr && inputs.volumetricCloudNoise != nullptr) {
            const terrainBounce::TerrainBounceSamplingUniforms bounceSampling =
                (inputs.terrainBounceRadianceMap != nullptr &&
                 inputs.terrainBounceRadianceMap->isActiveForCurrentFrame())
                    ? inputs.terrainBounceRadianceMap->samplingUniforms()
                    : terrainBounce::TerrainBounceSamplingUniforms{};
            SDL_GPUTexture* const bounceTexture = (inputs.terrainBounceRadianceMap != nullptr &&
                                                   inputs.terrainBounceRadianceMap->isActiveForCurrentFrame())
                                                      ? inputs.terrainBounceRadianceMap->radianceTexture()
                                                      : nullptr;
            if (!inputs.volumetricShadowMapRenderer->update(
                    targetCommands, preparedFrame, *inputs.volumetricCloudNoise, inputs.volumetricCloudAdvectionGrid,
                    bounceSampling, inputs.volumetricPlumeRenderer, options.clayGeometryMode, bounceTexture)) {
                return false;
            }
        }
        return true;
    };
    const auto buildSkyAtmosphereInputs = [&](SDL_GPUCommandBuffer* targetCommands) noexcept {
        return PlanetSurfaceSkyAtmosphereInputs{
            .commandBuffer = targetCommands,
            .skyUniforms = &skyUniforms,
            .volumetricCloudNoise = inputs.volumetricCloudNoise,
            .terrainBounceRadianceMap = inputs.terrainBounceRadianceMap,
            .volumetricCloudAdvectionGrid = inputs.volumetricCloudAdvectionGrid,
            .volumetricShadowMapRenderer = inputs.volumetricShadowMapRenderer,
            .viewportWidthPixels = skyViewportWidthPixels,
            .viewportHeightPixels = skyViewportHeightPixels,
            .hasOpaquePlanetSurface = hasAnyTerrainGeometry,
            .enableTemporalCloudReprojection = options.enableTemporalCloudReprojection,
            .hasDynamicCloudOrBouncePerturbation = !options.volumetricCloudImpulses.empty() ||
                                                   (inputs.volumetricPlumeRenderer != nullptr &&
                                                    inputs.volumetricPlumeRenderer->uploadedInstanceCount() > 0U),
            .hasPendingTerrainOrClipmapUpdate = surfaceClipmapHasPendingGpuUpdate,
            .cloudWindDriftSeconds = preparedFrame.surfaceUniforms.solarIrradianceAndLightingOptions.y,
            .externalInscatterTexture = transientHandles.skyAtmosphereInscatterTexture,
        };
    };

    if (runWaveZeroOnAuxiliaryCommandBuffer &&
        (inputs.atmosphereLookupTextures != nullptr || (inputs.skyRenderer != nullptr && hasAtmosphere) ||
         inputs.auroraAirglowRenderer != nullptr || inputs.terrainBounceRadianceMap != nullptr ||
         inputs.volumetricCloudAdvectionGrid != nullptr || inputs.volumetricShadowMapRenderer != nullptr)) {
        SDL_GPUCommandBuffer* auxiliaryComputeCommands =
            SDL_AcquireGPUCommandBuffer(inputs.graphicsDevice->deviceHandle());
        if (auxiliaryComputeCommands == nullptr) {
            return false;
        }
        bool auxiliaryRecorded = recordVolumetricCloudPrepasses(auxiliaryComputeCommands);
        if (auxiliaryRecorded && inputs.atmosphereLookupTextures != nullptr) {
            auxiliaryRecorded = inputs.atmosphereLookupTextures->prepareFrame(
                auxiliaryComputeCommands, preparedFrame, *inputs.volumetricCloudNoise, resolvedDepthWidthPixels,
                resolvedDepthHeightPixels, activeSceneViewport, hasAnyTerrainGeometry);
        }
        if (auxiliaryRecorded && inputs.skyRenderer != nullptr && hasAtmosphere) {
            auxiliaryRecorded =
                inputs.skyRenderer->prepareAtmosphereLayer(buildSkyAtmosphereInputs(auxiliaryComputeCommands));
            skyAtmosphereLayerRecorded = auxiliaryRecorded;
        }
        if (auxiliaryRecorded && inputs.auroraAirglowRenderer != nullptr) {
            auxiliaryRecorded = inputs.auroraAirglowRenderer->prepareAndRecordPasses(
                auxiliaryComputeCommands, preparedFrame, skyUniforms, skyViewportWidthPixels, skyViewportHeightPixels);
            auroraAirglowRecorded = auxiliaryRecorded;
        }
        if (!auxiliaryRecorded) {
            SDL_CancelGPUCommandBuffer(auxiliaryComputeCommands);
            if (inputs.terrainBounceRadianceMap != nullptr) {
                inputs.terrainBounceRadianceMap->finishSubmission(false);
            }
            if (inputs.volumetricCloudAdvectionGrid != nullptr) {
                inputs.volumetricCloudAdvectionGrid->finishSubmission(false);
            }
            if (inputs.volumetricShadowMapRenderer != nullptr) {
                inputs.volumetricShadowMapRenderer->finishSubmission(false);
            }
            if (inputs.atmosphereLookupTextures != nullptr) {
                inputs.atmosphereLookupTextures->finishSubmission(false);
            }
            if (inputs.auroraAirglowRenderer != nullptr) {
                inputs.auroraAirglowRenderer->finishSubmission(false);
            }
            if (inputs.skyRenderer != nullptr) {
                inputs.skyRenderer->finishSubmission(false);
            }
            return false;
        }
        const bool auxiliarySubmitted = SDL_SubmitGPUCommandBuffer(auxiliaryComputeCommands);
        if (inputs.terrainBounceRadianceMap != nullptr) {
            inputs.terrainBounceRadianceMap->finishSubmission(auxiliarySubmitted);
        }
        if (inputs.volumetricCloudAdvectionGrid != nullptr) {
            inputs.volumetricCloudAdvectionGrid->finishSubmission(auxiliarySubmitted);
        }
        if (inputs.volumetricShadowMapRenderer != nullptr) {
            inputs.volumetricShadowMapRenderer->finishSubmission(auxiliarySubmitted);
        }
        if (inputs.atmosphereLookupTextures != nullptr) {
            inputs.atmosphereLookupTextures->finishSubmission(auxiliarySubmitted);
        }
        if (inputs.auroraAirglowRenderer != nullptr) {
            inputs.auroraAirglowRenderer->finishSubmission(auxiliarySubmitted);
        }
        if (inputs.skyRenderer != nullptr) {
            inputs.skyRenderer->finishSubmission(auxiliarySubmitted);
        }
        if (!auxiliarySubmitted) {
            return false;
        }
    } else {
        if (!recordVolumetricCloudPrepasses(inputs.commandBuffer)) {
            return false;
        }
        if (inputs.atmosphereLookupTextures != nullptr) {
            if (asyncComputeOverlapEnabled && visibilityPipelineWillRun) {
                // Single-command-buffer overlap: bake Transmittance upfront (if dirty) and defer
                // AerialPerspectiveFroxels to Wave 4 behind VirtualShadowRasterize so it never delays
                // VisibilitySyncDepth on the critical path.
                if (!inputs.atmosphereLookupTextures->prepareSamplingAndTransmittancePass(
                        inputs.commandBuffer, preparedFrame, resolvedDepthWidthPixels, resolvedDepthHeightPixels,
                        activeSceneViewport, hasAnyTerrainGeometry)) {
                    return false;
                }
                aerialFroxelsDeferredToWaveFour = true;
            } else if (!inputs.atmosphereLookupTextures->prepareFrame(
                           inputs.commandBuffer, preparedFrame, *inputs.volumetricCloudNoise, resolvedDepthWidthPixels,
                           resolvedDepthHeightPixels, activeSceneViewport, hasAnyTerrainGeometry)) {
                return false;
            }
        }
    }

    const AtmosphereLookupSamplingUniforms sharedAtmosphereLookupUniforms =
        inputs.atmosphereLookupTextures != nullptr ? inputs.atmosphereLookupTextures->samplingUniforms()
                                                   : AtmosphereLookupSamplingUniforms{};
    if (!options.clayGeometryMode && inputs.horizonPanoramaRenderer != nullptr &&
        inputs.sparseSignedDistanceRenderer != nullptr &&
        inputs.sparseSignedDistanceRenderer->hasValidColumnContextClipmap()) {
        if (asyncComputeOverlapEnabled && visibilityPipelineWillRun) {
            horizonPanoramaDeferredToVisibilityWave = true;
        } else {
            const auto& sparseSdf = *inputs.sparseSignedDistanceRenderer;
            const std::uint32_t horizonDirtyRingMask = sparseSdf.lastDirtyClipmapRingMask() |
                                                       sparseSdf.lastMutatedSolidClipmapRingMask() |
                                                       sparseSdf.lastDirtyFluidClipmapRingMask();
            SDL_GPUTexture* directTransmittance = inputs.atmosphereLookupTextures != nullptr
                                                      ? inputs.atmosphereLookupTextures->directTransmittanceTexture()
                                                      : nullptr;
            if (!inputs.horizonPanoramaRenderer->prepareAndUpdateSlices(
                    inputs.commandBuffer, unjitteredSurfaceUniforms, sparseSdf.activeGridUniforms(),
                    sparseSdf.columnContextClipmapBuffer(), directTransmittance, sharedAtmosphereLookupUniforms,
                    sparseSdf.activeFrameIdentity(), horizonDirtyRingMask, options.allowProgressiveChunkStreaming,
                    inputs.volumetricCloudNoise, inputs.terrainBounceRadianceMap)) {
                return false;
            }
        }
    }

    const visibilityBuffer::VisibilityCameraFrameUniforms cameraFrameUniforms =
        visibilityBuffer::buildVisibilityCameraFrameUniforms(
            preparedFrame.explorerView, preparedFrame.cameraViewUp, preparedFrame.verticalFieldOfViewRadians,
            preparedFrame.aspectRatio, planetSurfaceCameraNearPlaneMeters, farPlaneMeters, resolvedDepthWidthPixels,
            resolvedDepthHeightPixels, activeSceneViewport,
            useTemporalSuperResolution ? temporalFramePlan.jitterNormalizedDeviceCoordinates : glm::vec2{0.0f, 0.0f});

    const bool deferVirtualShadowComputeToWaveThree = asyncComputeOverlapEnabled && visibilityPipelineWillRun &&
                                                      inputs.virtualShadowMapRenderer != nullptr && hasOpaqueTerrain &&
                                                      inputs.adaptiveTerrainRenderer != nullptr;
    const bool deferTranslucentFluidCullToWaveSeven = asyncComputeOverlapEnabled && visibilityPipelineWillRun;
    const SurfaceVisibilityOverlapHooks visibilityOverlapHooks{
        .asyncComputeOverlapEnabled = asyncComputeOverlapEnabled,
        .recordAerialFroxelsAfterVisibilityRaster = false,
        .recordHorizonPanoramaAfterVisibilityRaster = horizonPanoramaDeferredToVisibilityWave,
        .recordVirtualShadowComputeInPostVisibilityWave = deferVirtualShadowComputeToWaveThree,
        .deferTranslucentFluidHiZCull = deferTranslucentFluidCullToWaveSeven,
        .hasAnyTerrainGeometry = hasAnyTerrainGeometry,
        .unjitteredSurfaceUniforms = &unjitteredSurfaceUniforms,
        .sharedAtmosphereLookupUniforms = &sharedAtmosphereLookupUniforms,
    };

    bool visibilityResolved = false;
    if (!recordSurfaceVisibilityPasses(inputs, surfaceUniforms, cameraFrameUniforms, resolvedDepthWidthPixels,
                                       resolvedDepthHeightPixels, activeSceneViewport, hasOpaqueTerrain, hasOpaqueFluid,
                                       hasDynamicVoxels, transientHandles, visibilityResolved,
                                       visibilityOverlapHooks)) {
        return false;
    }

    if (inputs.virtualShadowMapRenderer != nullptr) {
        if (visibilityResolved && hasOpaqueTerrain && inputs.visibilityBufferRenderer != nullptr &&
            inputs.adaptiveTerrainRenderer != nullptr) {
            if (deferVirtualShadowComputeToWaveThree) {
                // Wave 4 (Graphics): 4096x4096 VSM shadow rasterization overlapped by SVT + ContactShadows + VBAO + RC.
                if (!inputs.virtualShadowMapRenderer->recordShadowRenderPass(
                        inputs.commandBuffer, unjitteredSurfaceUniforms, *inputs.adaptiveTerrainRenderer)) {
                    return false;
                }
            } else {
                const SurfaceFrameIdentity currentFrameIdentity =
                    inputs.sparseSignedDistanceRenderer != nullptr
                        ? inputs.sparseSignedDistanceRenderer->activeFrameIdentity()
                        : SurfaceFrameIdentity{};
                if (!inputs.virtualShadowMapRenderer->prepareAndRecordPasses(
                        inputs.commandBuffer, cameraFrameUniforms, unjitteredSurfaceUniforms, currentFrameIdentity,
                        inputs.relief, inputs.visibilityBufferRenderer->visibilityDepthBuffer(),
                        *inputs.adaptiveTerrainRenderer, options.allowProgressiveChunkStreaming,
                        transientHandles.virtualShadowDirtyPageWorkListBuffer,
                        transientHandles.virtualShadowPatchPageDrawPairsBuffer)) {
                    return false;
                }
            }
        } else {
            inputs.virtualShadowMapRenderer->resetFrameInactive();
        }
    }

    if (aerialFroxelsDeferredToWaveFour && inputs.atmosphereLookupTextures != nullptr &&
        !inputs.atmosphereLookupTextures->recordAerialPerspectiveFroxelPass(
            inputs.commandBuffer, preparedFrame, *inputs.volumetricCloudNoise, hasAnyTerrainGeometry)) {
        return false;
    }

    if (inputs.virtualTerrainTexturingRenderer != nullptr) {
        if (options.enableVirtualTerrainTexturing && !options.clayGeometryMode && visibilityResolved &&
            hasOpaqueTerrain && inputs.visibilityBufferRenderer != nullptr &&
            inputs.sparseSignedDistanceRenderer != nullptr && inputs.proceduralPbrTextureCache != nullptr) {
            const SurfaceFrameIdentity currentFrameIdentity =
                inputs.sparseSignedDistanceRenderer->activeFrameIdentity();
            if (!inputs.virtualTerrainTexturingRenderer->prepareAndRecordPasses(
                    inputs.commandBuffer, cameraFrameUniforms, unjitteredSurfaceUniforms, currentFrameIdentity,
                    inputs.relief, inputs.visibilityBufferRenderer->visibilityDepthBuffer(),
                    inputs.visibilityBufferRenderer->resources().resolvedSurfaceBuffer,
                    *inputs.sparseSignedDistanceRenderer, inputs.liveMesoTilePoolBindings,
                    *inputs.proceduralPbrTextureCache, options.allowProgressiveChunkStreaming,
                    preparedFrame.observerStreamingMotion, transientHandles.virtualTerrainDirtyPageWorkListBuffer)) {
                return false;
            }
        } else {
            inputs.virtualTerrainTexturingRenderer->resetFrameInactive();
        }
    }

    const bool useFastFroxelPipeline =
        visibilityResolved &&
        selectFastFroxelDeferredShadingPipeline(inputs, preparedFrame, surfaceUniforms, sharedAtmosphereLookupUniforms);
    const bool proceduralPbrCacheReady = inputs.proceduralPbrTextureCache != nullptr &&
                                         inputs.proceduralPbrTextureCache->cacheUniforms().cacheStatusAndCounts.x != 0U;
    const bool variableRateShadingActive = options.enableVariableRateShading && visibilityResolved &&
                                           useLinearHdrPipeline && useFastFroxelPipeline && !options.clayGeometryMode &&
                                           proceduralPbrCacheReady;

    bool contactShadowsActive = false;
    bool deferredTileResetCompleted = false;
    if (asyncComputeOverlapEnabled) {
        // Wave 4 (AsyncCompute overlapped behind VSM raster): Merged ContactShadows + ResetDeferredTileClassification.
        if (visibilityResolved && inputs.visibilityBufferRenderer != nullptr) {
            if (!recordMergedContactShadowsAndTileResetWave(inputs.commandBuffer, inputs.visibilityBufferRenderer,
                                                            inputs.contactShadowsRenderer, cameraFrameUniforms,
                                                            surfaceUniforms, options.enableScreenSpaceContactShadows,
                                                            contactShadowsActive, deferredTileResetCompleted)) {
                return false;
            }
        }
    } else if (visibilityResolved && inputs.visibilityBufferRenderer != nullptr &&
               inputs.contactShadowsRenderer != nullptr && options.enableScreenSpaceContactShadows) {
        if (!inputs.contactShadowsRenderer->recordPass(
                inputs.commandBuffer, inputs.visibilityBufferRenderer->visibilityDepthBuffer(),
                inputs.visibilityBufferRenderer->resources().resolvedSurfaceBuffer, cameraFrameUniforms,
                surfaceUniforms, true, true)) {
            return false;
        }
        contactShadowsActive = true;
    }

    const auto buildTileClassificationInputs = [&](SurfaceFrameIdentity& currentFrameIdentityOut,
                                                   glm::vec3& currentEyeProjectedMetersOut,
                                                   glm::vec3& currentCameraLookUnitOut) noexcept {
        currentFrameIdentityOut = resolveTemporalSurfaceFrameIdentity(inputs.sparseSignedDistanceRenderer,
                                                                      preparedFrame, unjitteredSurfaceUniforms);
        currentEyeProjectedMetersOut = glm::vec3(unjitteredSurfaceUniforms.eyeMetersAndRadius);
        currentCameraLookUnitOut = glm::normalize(glm::vec3(preparedFrame.explorerView.look));
        const bool useTemporalMotionHistory = useTemporalSuperResolution && temporalFramePlan.historyValid;
        const bool useVisibilityMotionHistory =
            !useTemporalMotionHistory &&
            inputs.visibilityBufferRenderer->hasValidPreviousCameraMotion(
                currentFrameIdentityOut, currentEyeProjectedMetersOut, currentCameraLookUnitOut);
        const glm::mat4 previousUnjitteredViewProjection =
            useTemporalMotionHistory ? temporalFramePlan.previousUnjitteredViewProjection
                                     : (useVisibilityMotionHistory
                                            ? inputs.visibilityBufferRenderer->previousCameraUnjitteredViewProjection()
                                            : unjitteredSurfaceUniforms.viewProjection);
        const glm::vec3 cameraDisplacementProjectedMeters =
            useTemporalMotionHistory
                ? temporalFramePlan.cameraDisplacementProjectedMeters
                : (useVisibilityMotionHistory ? (currentEyeProjectedMetersOut -
                                                 inputs.visibilityBufferRenderer->previousCameraEyeProjectedMeters())
                                              : glm::vec3{0.0f, 0.0f, 0.0f});
        return visibilityBuffer::VariableRateShadingClassificationInputs{
            .enableVariableRateShading = variableRateShadingActive,
            .hasValidPreviousCamera = useTemporalMotionHistory || useVisibilityMotionHistory,
            .captureTelemetryCounters = variableRateShadingActive,
            .previousUnjitteredViewProjection = previousUnjitteredViewProjection,
            .cameraDisplacementProjectedMeters = cameraDisplacementProjectedMeters,
            .currentJitterViewportCoordinates =
                useTemporalSuperResolution ? temporalFramePlan.jitterViewportCoordinates : glm::vec2{0.0f, 0.0f},
            .aerialPerspectiveOpticalDepthTexture = inputs.atmosphereLookupTextures != nullptr
                                                        ? inputs.atmosphereLookupTextures->aerialOpticalDepthTexture()
                                                        : nullptr,
            .contactShadowBentNormalTexture =
                contactShadowsActive ? inputs.contactShadowsRenderer->outputTexture() : nullptr,
            .atmosphereLookupUniforms = sharedAtmosphereLookupUniforms,
        };
    };

    if (!asyncComputeOverlapEnabled && visibilityResolved && inputs.visibilityBufferRenderer != nullptr) {
        SurfaceFrameIdentity currentFrameIdentity{};
        glm::vec3 currentEyeProjectedMeters{0.0f, 0.0f, 0.0f};
        glm::vec3 currentCameraLookUnit{0.0f, 0.0f, -1.0f};
        const visibilityBuffer::VariableRateShadingClassificationInputs variableRateInputs =
            buildTileClassificationInputs(currentFrameIdentity, currentEyeProjectedMeters, currentCameraLookUnit);
        if (!inputs.visibilityBufferRenderer->recordClassifyDeferredShadingTilesPass(
                inputs.commandBuffer, cameraFrameUniforms, surfaceUniforms, inputs.virtualTerrainTexturingRenderer,
                variableRateInputs)) {
            return false;
        }
        inputs.visibilityBufferRenderer->stageCameraMotionHistory(unjitteredSurfaceUniforms.viewProjection,
                                                                  currentEyeProjectedMeters, currentCameraLookUnit,
                                                                  currentFrameIdentity);
    }

    bool visibilityBitmaskOcclusionActive = false;
    bool visibilityBitmaskFilterPending = false;
    if (inputs.visibilityBitmaskOcclusionRenderer != nullptr) {
        if (visibilityResolved && inputs.visibilityBufferRenderer != nullptr &&
            options.enableVisibilityBitmaskOcclusion) {
            const SurfaceFrameIdentity currentFrameIdentity = resolveTemporalSurfaceFrameIdentity(
                inputs.sparseSignedDistanceRenderer, preparedFrame, surfaceUniforms);
            const visibilityBitmaskOcclusion::VisibilityBitmaskOcclusionPassInputs bitmaskInputs{
                .commandBuffer = inputs.commandBuffer,
                .visibilityDepthBuffer = inputs.visibilityBufferRenderer->visibilityDepthBuffer(),
                .resolvedSurfaceBuffer = inputs.visibilityBufferRenderer->resources().resolvedSurfaceBuffer,
                .hierarchicalDepthPyramidTexture = inputs.visibilityBufferRenderer->hiZPyramidTexture(),
                .hierarchicalDepthPyramidMipCount = inputs.visibilityBufferRenderer->hiZPyramidMipCount(),
                .previousSceneColorTexture = useLinearHdrPipeline ? activeSceneColorTarget : nullptr,
                .cameraFrameUniforms = &cameraFrameUniforms,
                .currentViewProjection = surfaceUniforms.viewProjection,
                .currentEyeProjectedMeters = glm::vec3(surfaceUniforms.eyeMetersAndRadius),
                .currentCameraLookUnit = glm::normalize(glm::vec3(preparedFrame.explorerView.look)),
                .currentCameraRightUnit = glm::normalize(glm::vec3(preparedFrame.explorerView.right)),
                .frameIdentity = currentFrameIdentity,
                .enableMicroBounce = useLinearHdrPipeline,
                .enableTemporalRotation = useTemporalSuperResolution,
                .externalRawOcclusionAndBounceTexture = transientHandles.visibilityBitmaskRawTexture,
                .externalFilteredOcclusionAndBounceTexture = transientHandles.visibilityBitmaskFilteredTexture,
            };
            if (asyncComputeOverlapEnabled) {
                if (!inputs.visibilityBitmaskOcclusionRenderer->recordRawPass(bitmaskInputs)) {
                    return false;
                }
                visibilityBitmaskFilterPending = true;
            } else if (!inputs.visibilityBitmaskOcclusionRenderer->recordPass(bitmaskInputs)) {
                return false;
            }
            visibilityBitmaskOcclusionActive = true;
        } else {
            inputs.visibilityBitmaskOcclusionRenderer->resetFrameInactive();
        }
    }

    bool radianceCascadesActive = false;
    bool radianceCascadesMergePending = false;
    radianceCascades::RadianceCascadesPassInputs stagedRadianceCascadeInputs{};
    if (inputs.radianceCascadesRenderer != nullptr) {
        if (visibilityResolved && inputs.visibilityBufferRenderer != nullptr && options.enableRadianceCascades &&
            !options.clayGeometryMode) {
            const SurfaceFrameIdentity currentFrameIdentity = resolveTemporalSurfaceFrameIdentity(
                inputs.sparseSignedDistanceRenderer, preparedFrame, surfaceUniforms);
            const bool surfaceClipmapReady = inputs.surfaceClipmap != nullptr &&
                                             inputs.surfaceClipmap->hasBakedLighting() &&
                                             inputs.surfaceClipmap->heightRadianceTexture() != nullptr &&
                                             inputs.surfaceClipmap->sampler() != nullptr;
            stagedRadianceCascadeInputs = radianceCascades::RadianceCascadesPassInputs{
                .commandBuffer = inputs.commandBuffer,
                .visibilityDepthBuffer = inputs.visibilityBufferRenderer->visibilityDepthBuffer(),
                .resolvedSurfaceBuffer = inputs.visibilityBufferRenderer->resources().resolvedSurfaceBuffer,
                .hierarchicalDepthPyramidTexture = inputs.visibilityBufferRenderer->hiZPyramidTexture(),
                .hierarchicalDepthPyramidMipCount = inputs.visibilityBufferRenderer->hiZPyramidMipCount(),
                .previousSceneColorTexture = useLinearHdrPipeline ? activeSceneColorTarget : nullptr,
                .surfaceClipmapHeightRadianceTexture =
                    surfaceClipmapReady ? inputs.surfaceClipmap->heightRadianceTexture() : nullptr,
                .surfaceClipmapSampler = surfaceClipmapReady ? inputs.surfaceClipmap->sampler() : nullptr,
                .surfaceClipmapUniforms = surfaceClipmapReady ? &surfaceUniforms.surfaceClipmap : nullptr,
                .cameraFrameUniforms = &cameraFrameUniforms,
                .currentViewProjection = surfaceUniforms.viewProjection,
                .currentEyeProjectedMeters = glm::vec3(surfaceUniforms.eyeMetersAndRadius),
                .currentCameraLookUnit = glm::normalize(glm::vec3(preparedFrame.explorerView.look)),
                .currentCameraRightUnit = glm::normalize(glm::vec3(preparedFrame.explorerView.right)),
                .planetRadiusMeters = surfaceUniforms.eyeMetersAndRadius.w,
                .atmospherePressureScale = surfaceUniforms.solarIrradianceAndLightingOptions.z,
                .localSunDirectionAndIrradiance = glm::vec4(glm::vec3(surfaceUniforms.localSunAndCellsPerSide),
                                                            surfaceUniforms.solarIrradianceAndLightingOptions.x),
                .ambientMoltenSkinParameters = surfaceUniforms.ambientMoltenSkinParameters,
                .frameIdentity = currentFrameIdentity,
                .enableSkyDomeEmission = false,
                .treatSceneColorAsCurrentFrameDirect = false,
                .indirectGain = radianceCascades::defaultRadianceCascadeIndirectGain,
                .externalSceneRadiancePyramidTexture = transientHandles.radianceCascadesSceneProxyTexture,
            };
            if (asyncComputeOverlapEnabled) {
                if (!inputs.radianceCascadesRenderer->recordSceneProxyPass(stagedRadianceCascadeInputs)) {
                    return false;
                }
                radianceCascadesMergePending = true;
            } else if (!inputs.radianceCascadesRenderer->recordPass(stagedRadianceCascadeInputs)) {
                return false;
            }
            radianceCascadesActive = true;
        } else {
            inputs.radianceCascadesRenderer->resetFrameInactive();
        }
    }

    // Wave 5 (AsyncCompute Merged(VBAO Filter + ClassifyDeferredShadingTiles) + RadianceCascades Trace/Merge/Resolve).
    if (asyncComputeOverlapEnabled) {
        if (!skyAtmosphereLayerRecorded && inputs.skyRenderer != nullptr && hasAtmosphere &&
            !inputs.skyRenderer->prepareAtmosphereLayer(buildSkyAtmosphereInputs(inputs.commandBuffer))) {
            return false;
        }
        if (visibilityResolved && inputs.visibilityBufferRenderer != nullptr) {
            SurfaceFrameIdentity currentFrameIdentity{};
            glm::vec3 currentEyeProjectedMeters{0.0f, 0.0f, 0.0f};
            glm::vec3 currentCameraLookUnit{0.0f, 0.0f, -1.0f};
            const visibilityBuffer::VariableRateShadingClassificationInputs variableRateInputs =
                buildTileClassificationInputs(currentFrameIdentity, currentEyeProjectedMeters, currentCameraLookUnit);
            if (!recordMergedOcclusionFilterAndTileClassifyWave(
                    inputs.commandBuffer, inputs.visibilityBufferRenderer, inputs.visibilityBitmaskOcclusionRenderer,
                    inputs.virtualTerrainTexturingRenderer, cameraFrameUniforms, surfaceUniforms, variableRateInputs,
                    visibilityBitmaskFilterPending, deferredTileResetCompleted)) {
                return false;
            }
            inputs.visibilityBufferRenderer->stageCameraMotionHistory(unjitteredSurfaceUniforms.viewProjection,
                                                                      currentEyeProjectedMeters, currentCameraLookUnit,
                                                                      currentFrameIdentity);
        }
        if (radianceCascadesMergePending && inputs.radianceCascadesRenderer != nullptr &&
            !inputs.radianceCascadesRenderer->recordTraceMergeAndResolvePasses(stagedRadianceCascadeInputs)) {
            return false;
        }
    }

    if (!auroraAirglowRecorded && inputs.auroraAirglowRenderer != nullptr) {
        if (!inputs.auroraAirglowRenderer->prepareAndRecordPasses(inputs.commandBuffer, preparedFrame, skyUniforms,
                                                                  skyViewportWidthPixels, skyViewportHeightPixels)) {
            return false;
        }
    }

    const bool auroraAirglowActive =
        inputs.auroraAirglowRenderer != nullptr && inputs.auroraAirglowRenderer->isActiveForCurrentFrame();
    const bool virtualShadowActiveForVolumetric =
        inputs.virtualShadowMapRenderer != nullptr && inputs.virtualShadowMapRenderer->isActiveForCurrentFrame();
    const bool surfaceClipmapActiveForVolumetric =
        inputs.surfaceClipmap != nullptr && inputs.surfaceClipmap->heightEmissionTexture() != nullptr &&
        inputs.surfaceClipmap->indirectIrradianceTexture() != nullptr && inputs.surfaceClipmap->sampler() != nullptr;
    const bool transmittanceLookupActiveForVolumetric =
        inputs.atmosphereLookupTextures != nullptr &&
        inputs.atmosphereLookupTextures->directTransmittanceTexture() != nullptr &&
        sharedAtmosphereLookupUniforms.aerialRangeAndLookupFlags.w > 0.5f;
    const bool sparseSdfAvailableForVolumetric = inputs.sparseSignedDistanceRenderer != nullptr &&
                                                 inputs.sparseSignedDistanceRenderer->hasValidColumnContextClipmap();
    const bool cameraSubmergedUnderwater = options.enableUnifiedGpuFluidPipeline &&
                                           inputs.unifiedFluidRenderer != nullptr &&
                                           inputs.unifiedFluidRenderer->isCameraSubmergedUnderwater();
    const visibilityBuffer::VisibilityCameraFrameUniforms unjitteredCameraFrameUniforms =
        useTemporalSuperResolution
            ? visibilityBuffer::buildVisibilityCameraFrameUniforms(
                  preparedFrame.explorerView, preparedFrame.cameraViewUp, preparedFrame.verticalFieldOfViewRadians,
                  preparedFrame.aspectRatio, planetSurfaceCameraNearPlaneMeters, farPlaneMeters,
                  resolvedDepthWidthPixels, resolvedDepthHeightPixels, activeSceneViewport)
            : cameraFrameUniforms;
    const volumetricFog::VolumetricFogPassInputs volumetricFogInputs{
        .commandBuffer = inputs.commandBuffer,
        .activeSceneColorTarget = activeSceneColorTarget,
        .sceneDepthTexture = inputs.depthTarget,
        .destinationColorFormat =
            useLinearHdrPipeline ? inputs.filmicPostProcess->hdrSceneFormat() : activeDestinationColorFormat,
        .targetWidthPixels = resolvedDepthWidthPixels,
        .targetHeightPixels = resolvedDepthHeightPixels,
        .activeSceneViewport = activeSceneViewport,
        .cameraFrameUniforms = &unjitteredCameraFrameUniforms,
        .unjitteredSurfaceUniforms = &unjitteredSurfaceUniforms,
        .virtualShadowMapUniforms =
            virtualShadowActiveForVolumetric ? &inputs.virtualShadowMapRenderer->currentUniforms() : nullptr,
        .explorer = inputs.explorer,
        .explorerView = &preparedFrame.explorerView,
        .planetRadiusMeters = preparedFrame.planetRadiusMeters,
        .frameIdentity = resolveTemporalSurfaceFrameIdentity(inputs.sparseSignedDistanceRenderer, preparedFrame,
                                                             unjitteredSurfaceUniforms),
        .volumetricCloudShapeTexture =
            inputs.volumetricCloudNoise != nullptr ? inputs.volumetricCloudNoise->shapeVolumeTexture() : nullptr,
        .volumetricCloudDetailTexture =
            inputs.volumetricCloudNoise != nullptr ? inputs.volumetricCloudNoise->detailVolumeTexture() : nullptr,
        .volumetricCloudNoiseSampler =
            inputs.volumetricCloudNoise != nullptr ? inputs.volumetricCloudNoise->volumeSampler() : nullptr,
        .sparseSignedDistanceBrickAtlasTexture =
            sparseSdfAvailableForVolumetric ? inputs.sparseSignedDistanceRenderer->brickAtlasTexture() : nullptr,
        .sparseSignedDistanceIndirectionTexture = sparseSdfAvailableForVolumetric
                                                      ? inputs.sparseSignedDistanceRenderer->indirectionClipmapTexture()
                                                      : nullptr,
        .columnContextClipmapBuffer = sparseSdfAvailableForVolumetric
                                          ? inputs.sparseSignedDistanceRenderer->columnContextClipmapBuffer()
                                          : nullptr,
        .sparseSignedDistanceGridStateBuffer =
            sparseSdfAvailableForVolumetric ? inputs.sparseSignedDistanceRenderer->gridStateStorageBuffer() : nullptr,
        .virtualShadowPhysicalAtlasTexture =
            virtualShadowActiveForVolumetric ? inputs.virtualShadowMapRenderer->physicalPagePoolTexture() : nullptr,
        .virtualShadowPageTableBuffer =
            virtualShadowActiveForVolumetric ? inputs.virtualShadowMapRenderer->virtualPageTableBuffer() : nullptr,
        .surfaceLightingClipmapHeightTexture =
            surfaceClipmapActiveForVolumetric ? inputs.surfaceClipmap->heightEmissionTexture() : nullptr,
        .surfaceLightingClipmapIndirectTexture =
            surfaceClipmapActiveForVolumetric ? inputs.surfaceClipmap->indirectIrradianceTexture() : nullptr,
        .surfaceLightingClipmapSampler = surfaceClipmapActiveForVolumetric ? inputs.surfaceClipmap->sampler() : nullptr,
        .atmosphereDirectTransmittanceTexture = transmittanceLookupActiveForVolumetric
                                                    ? inputs.atmosphereLookupTextures->directTransmittanceTexture()
                                                    : nullptr,
        .radianceCascadesIndirectTexture =
            radianceCascadesActive ? inputs.radianceCascadesRenderer->outputTexture() : nullptr,
        .hierarchicalDepthPyramidTexture = (visibilityResolved && inputs.visibilityBufferRenderer != nullptr)
                                               ? inputs.visibilityBufferRenderer->hiZPyramidTexture()
                                               : nullptr,
        .hierarchicalDepthPyramidMipCount = (visibilityResolved && inputs.visibilityBufferRenderer != nullptr)
                                                ? inputs.visibilityBufferRenderer->hiZPyramidMipCount()
                                                : 0U,
        .auroraAmbientIrradianceBuffer =
            auroraAirglowActive ? inputs.auroraAirglowRenderer->ambientIrradianceLobesBufferOrFallback() : nullptr,
        .volumetricBeerShadowBuffer = inputs.volumetricShadowMapRenderer != nullptr
                                          ? inputs.volumetricShadowMapRenderer->shadowMapStorageBuffer()
                                          : nullptr,
        .dynamicVoxels = options.dynamicVoxels,
        .volumetricPlumes = options.volumetricPlumes,
        .explicitLocalLights = options.volumetricLocalLights,
        .densityMultiplier = options.volumetricFogDensityMultiplier,
        .blueNoiseFrameIndexOverride = options.blueNoiseDitherFrameIndexOverride,
        .sparseSignedDistanceActive =
            sparseSdfAvailableForVolumetric && inputs.sparseSignedDistanceRenderer->isActiveForCurrentFrame(),
        .columnContextClipmapActive = sparseSdfAvailableForVolumetric,
        .virtualShadowMapActive = virtualShadowActiveForVolumetric,
        .surfaceClipmapActive = surfaceClipmapActiveForVolumetric,
        .atmosphereTransmittanceLookupActive = transmittanceLookupActiveForVolumetric,
        .radianceCascadesActive = radianceCascadesActive,
        .auroraAmbientActive = auroraAirglowActive,
        .useLinearHdrPipeline = useLinearHdrPipeline,
        .clayGeometryMode = options.clayGeometryMode,
        .enableVolumetricFog = options.enableVolumetricFroxelFog && !cameraSubmergedUnderwater,
    };
    const bool volumetricFogActive =
        inputs.volumetricFogRenderer != nullptr && volumetricFog::isVolumetricFogPassActive(volumetricFogInputs);

    surfaceUniforms.regionalGeometry.x =
        (contactShadowsActive ? 1U : 0U) | (visibilityBitmaskOcclusionActive ? 2U : 0U) |
        (radianceCascadesActive ? 4U : 0U) | (auroraAirglowActive ? 8U : 0U) | (volumetricFogActive ? 16U : 0U);

    const AtmosphereLookupSamplingUniforms* const sharedAtmosphereLookupPointer =
        inputs.atmosphereLookupTextures != nullptr ? &sharedAtmosphereLookupUniforms : nullptr;
    const visibilityBuffer::DeferredSurfaceShadingBindings deferredShadingBindings{
        .atmosphereLookupUniforms = sharedAtmosphereLookupPointer,
        .surfaceClipmap = inputs.surfaceClipmap,
        .volumetricCloudNoise = inputs.volumetricCloudNoise,
        .atmosphereLookupTextures = inputs.atmosphereLookupTextures,
        .sparseSignedDistanceRenderer = inputs.sparseSignedDistanceRenderer,
        .proceduralPbrTextureCache = inputs.proceduralPbrTextureCache,
        .virtualShadowMapRenderer = inputs.virtualShadowMapRenderer,
        .contactShadowsRenderer = contactShadowsActive ? inputs.contactShadowsRenderer : nullptr,
        .visibilityBitmaskOcclusionRenderer =
            visibilityBitmaskOcclusionActive ? inputs.visibilityBitmaskOcclusionRenderer : nullptr,
        .virtualTerrainTexturingRenderer = inputs.virtualTerrainTexturingRenderer,
        .radianceCascadesRenderer = radianceCascadesActive ? inputs.radianceCascadesRenderer : nullptr,
        .auroraAirglowRenderer = auroraAirglowActive ? inputs.auroraAirglowRenderer : nullptr,
        .volumetricShadowMapRenderer = inputs.volumetricShadowMapRenderer,
    };

    // Wave 6 (Graphics CoarseVariableRateShading || AsyncCompute EpipolarGodRaysBuild).
    if (variableRateShadingActive && inputs.visibilityBufferRenderer != nullptr) {
        if (!inputs.visibilityBufferRenderer->recordCoarseVariableRateShadingPass(
                inputs.commandBuffer, cameraFrameUniforms, surfaceUniforms, deferredShadingBindings)) {
            return false;
        }
    }

    const auto buildEpipolarPassInputs = [&]() noexcept {
        const bool virtualShadowActive =
            inputs.virtualShadowMapRenderer != nullptr && inputs.virtualShadowMapRenderer->isActiveForCurrentFrame();
        const bool surfaceClipmapActive =
            inputs.surfaceClipmap != nullptr && inputs.surfaceClipmap->heightEmissionTexture() != nullptr;
        const bool transmittanceLookupActive =
            inputs.atmosphereLookupTextures != nullptr &&
            inputs.atmosphereLookupTextures->directTransmittanceTexture() != nullptr &&
            sharedAtmosphereLookupUniforms.aerialRangeAndLookupFlags.w > 0.5f;
        return epipolarGodRays::EpipolarGodRaysPassInputs{
            .commandBuffer = inputs.commandBuffer,
            .activeSceneColorTarget = activeSceneColorTarget,
            .visibilityDepthBuffer = inputs.visibilityBufferRenderer->visibilityDepthBuffer(),
            .virtualShadowPhysicalAtlasTexture =
                virtualShadowActive ? inputs.virtualShadowMapRenderer->physicalPagePoolTexture() : nullptr,
            .virtualShadowPageTableBuffer =
                virtualShadowActive ? inputs.virtualShadowMapRenderer->virtualPageTableBuffer() : nullptr,
            .virtualShadowMapUniforms =
                virtualShadowActive ? &inputs.virtualShadowMapRenderer->currentUniforms() : nullptr,
            .surfaceLightingClipmapHeightTexture =
                surfaceClipmapActive ? inputs.surfaceClipmap->heightEmissionTexture() : nullptr,
            .surfaceLightingClipmapSampler = surfaceClipmapActive ? inputs.surfaceClipmap->sampler() : nullptr,
            .atmosphereDirectTransmittanceTexture =
                transmittanceLookupActive ? inputs.atmosphereLookupTextures->directTransmittanceTexture() : nullptr,
            .cameraFrameUniforms = &cameraFrameUniforms,
            .surfaceUniforms = &surfaceUniforms,
            .activeSceneViewport = activeSceneViewport,
            .virtualShadowMapActive = virtualShadowActive,
            .surfaceClipmapActive = surfaceClipmapActive,
            .atmosphereTransmittanceLookupActive = transmittanceLookupActive,
            .useLinearHdrPipeline = useLinearHdrPipeline,
            .destinationColorFormat =
                useLinearHdrPipeline ? inputs.filmicPostProcess->hdrSceneFormat() : activeDestinationColorFormat,
            .clayGeometryMode = options.clayGeometryMode,
            .enqueueAsyncTelemetryReadback = true,
            .externalSliceEndpointsBuffer = transientHandles.epipolarSliceEndpointsBuffer,
            .externalRaymarchWorkListBuffer = transientHandles.epipolarRaymarchWorkListBuffer,
            .volumetricBeerShadowBuffer = inputs.volumetricShadowMapRenderer != nullptr
                                              ? inputs.volumetricShadowMapRenderer->shadowMapStorageBuffer()
                                              : nullptr,
        };
    };

    bool epipolarOverlappedComputeActive = false;
    epipolarGodRays::EpipolarGodRaysPassInputs stagedEpipolarInputs{};
    if (asyncComputeOverlapEnabled && inputs.epipolarGodRaysRenderer != nullptr) {
        if (options.enableEpipolarGodRays && !options.clayGeometryMode && visibilityResolved &&
            inputs.visibilityBufferRenderer != nullptr) {
            stagedEpipolarInputs = buildEpipolarPassInputs();
            if (!inputs.epipolarGodRaysRenderer->prepareAndRecordBuildSlicesPass(stagedEpipolarInputs,
                                                                                 epipolarOverlappedComputeActive)) {
                return false;
            }
        } else {
            inputs.epipolarGodRaysRenderer->resetFrameInactive();
        }
    }

    // Wave 6 (AsyncCompute VolumetricFogInject overlapped behind CoarseVariableRateShading; Serial runs Pass 1+2).
    if (inputs.volumetricFogRenderer != nullptr) {
        if (!inputs.volumetricFogRenderer->prepareAndRecordInjectPass(volumetricFogInputs)) {
            return false;
        }
        if (!asyncComputeOverlapEnabled && !inputs.volumetricFogRenderer->recordIntegratePass(inputs.commandBuffer)) {
            return false;
        }
    }

    // Serial mode prepares SkyAtmosphereLayer immediately before DeferredComposite so its transient inscatter target
    // aliases sequentially after VisibilityBitmaskRaw and RadianceCascadesSceneProxy.
    if (!asyncComputeOverlapEnabled && inputs.skyRenderer != nullptr && hasAtmosphere &&
        !inputs.skyRenderer->prepareAtmosphereLayer(buildSkyAtmosphereInputs(inputs.commandBuffer))) {
        return false;
    }

    const bool hasVolumetricPlumes = inputs.volumetricPlumeRenderer->uploadedInstanceCount() != 0U;
    const bool hasNarrowRangeFluidParticles = options.enableUnifiedGpuFluidPipeline &&
                                              inputs.unifiedFluidRenderer != nullptr &&
                                              inputs.unifiedFluidRenderer->hasActiveThreeDimensionalParticles();
    SDL_GPUColorTargetInfo colorTargetInformation{
        .texture = activeSceneColorTarget,
        .clear_color =
            useLinearHdrPipeline ? SDL_FColor{0.0f, 0.0f, 0.0f, 1.0f} : SDL_FColor{0.010f, 0.012f, 0.018f, 1.0f},
        .load_op = SDL_GPU_LOADOP_CLEAR,
        .store_op = SDL_GPU_STOREOP_STORE,
    };
    SDL_GPUDepthStencilTargetInfo depthTargetInformation{
        .texture = inputs.depthTarget,
        .clear_depth = 0.0f,
        .load_op = SDL_GPU_LOADOP_CLEAR,
        .store_op = (hasTranslucentFluid || hasNarrowRangeFluidParticles || hasVolumetricPlumes ||
                     useTemporalSuperResolution || volumetricFogActive)
                        ? SDL_GPU_STOREOP_STORE
                        : SDL_GPU_STOREOP_DONT_CARE,
    };
    SDL_GPURenderPass* renderPass =
        SDL_BeginGPURenderPass(inputs.commandBuffer, &colorTargetInformation, 1U, &depthTargetInformation);
    if (renderPass == nullptr) {
        return false;
    }
    if (activeSceneViewport && activeSceneViewport->w > 0 && activeSceneViewport->h > 0) {
        const SDL_Rect& viewportRectangle = *activeSceneViewport;
        const SDL_GPUViewport gpuViewport{static_cast<float>(viewportRectangle.x),
                                          static_cast<float>(viewportRectangle.y),
                                          static_cast<float>(viewportRectangle.w),
                                          static_cast<float>(viewportRectangle.h),
                                          0.0f,
                                          1.0f};
        SDL_SetGPUViewport(renderPass, &gpuViewport);
        SDL_SetGPUScissor(renderPass, &viewportRectangle);
    }

    if (visibilityResolved && inputs.visibilityBufferRenderer != nullptr) {
        inputs.visibilityBufferRenderer->recordDeferredSurfaceShadingDraw(
            renderPass, inputs.commandBuffer, cameraFrameUniforms, surfaceUniforms, deferredShadingBindings,
            useLinearHdrPipeline, useFastFroxelPipeline, true, activeDestinationColorFormat);
    }
    if (inputs.skyRenderer != nullptr) {
        SDL_GPUTexture* auroraSkyLayerTexture = inputs.auroraAirglowRenderer != nullptr
                                                    ? inputs.auroraAirglowRenderer->skyLayerTextureOrFallback()
                                                    : nullptr;
        inputs.skyRenderer->drawComposite(renderPass, inputs.commandBuffer, skyUniforms, *inputs.skyTextures,
                                          useLinearHdrPipeline, activeDestinationColorFormat, auroraSkyLayerTexture);
    }
    if (!options.clayGeometryMode && inputs.horizonPanoramaRenderer != nullptr &&
        inputs.sparseSignedDistanceRenderer != nullptr &&
        inputs.sparseSignedDistanceRenderer->hasValidColumnContextClipmap()) {
        SDL_GPUBuffer* liveVisibilityDepthBuffer =
            (visibilityResolved && inputs.visibilityBufferRenderer != nullptr)
                ? inputs.visibilityBufferRenderer->resources().visibilityDepthBuffer
                : nullptr;
        inputs.horizonPanoramaRenderer->drawComposite(renderPass, inputs.commandBuffer, cameraFrameUniforms,
                                                      surfaceUniforms, glm::vec3(preparedFrame.explorerView.look),
                                                      liveVisibilityDepthBuffer, visibilityResolved,
                                                      useLinearHdrPipeline, activeDestinationColorFormat);
    }
    SDL_EndGPURenderPass(renderPass);

    // #730 Pre-Translucent Analytic Refractive Water Caustics (Jacobian + Chromatic Dispersion):
    // Modulates sunlit submerged VisBuffer seabeds BEFORE TranslucentFluidOpaqueCopy so BOTH above-water Snell
    // refraction and underwater camera views inherit crisp RGB-dispersed caustic webs directly from live wave slopes.
    const SDL_GPUTextureFormat activeSceneColorFormat =
        useLinearHdrPipeline ? inputs.filmicPostProcess->hdrSceneFormat() : activeDestinationColorFormat;
    if (visibilityResolved && hasTranslucentFluid && !options.clayGeometryMode &&
        options.enableUnifiedGpuFluidPipeline && options.enableRefractiveWaterCaustics &&
        inputs.unifiedFluidRenderer != nullptr && inputs.sparseSignedDistanceRenderer != nullptr &&
        inputs.visibilityBufferRenderer != nullptr) {
        const unifiedFluid::UnifiedFluidSubmergedCausticsPassInputs causticsInputs{
            .commandBuffer = inputs.commandBuffer,
            .activeSceneColorTarget = activeSceneColorTarget,
            .colorTargetFormat = activeSceneColorFormat,
            .visibilityDepthBuffer = inputs.visibilityBufferRenderer->visibilityDepthBuffer(),
            .resolvedSurfaceBuffer = inputs.visibilityBufferRenderer->resources().resolvedSurfaceBuffer,
            .columnContextClipmapBuffer = inputs.sparseSignedDistanceRenderer->columnContextClipmapBuffer(),
            .sparseSdfGridUniforms = &inputs.sparseSignedDistanceRenderer->activeGridUniforms(),
            .oceanWaveFieldTextures = inputs.oceanWaveFieldTextures,
            .surfaceClipmap = inputs.surfaceClipmap,
            .cameraFrameUniforms = &cameraFrameUniforms,
            .surfaceUniforms = &surfaceUniforms,
            .backingWidthPixels = resolvedDepthWidthPixels,
            .backingHeightPixels = resolvedDepthHeightPixels,
            .nearPlaneMeters = planetSurfaceCameraNearPlaneMeters,
            .farPlaneMeters = farPlaneMeters,
            .useLinearHdrPipeline = useLinearHdrPipeline,
            .activeSceneViewport = activeSceneViewport,
        };
        if (!inputs.unifiedFluidRenderer->recordSubmergedCausticsPass(
                causticsInputs, inputs.sparseSignedDistanceRenderer->gridStateStorageBuffer())) {
            return false;
        }
    }

    // Wave 7 (AsyncCompute overlapped directly behind DeferredSurfaceShadingAndSkyComposite):
    // Merged EpipolarGodRaysRaymarch + CullTranslucentFluidAgainstHiZ, followed by EpipolarGodRaysInterpolate.
    if (asyncComputeOverlapEnabled) {
        if (!recordMergedEpipolarRaymarchAndFluidCullWave(inputs.commandBuffer, inputs.epipolarGodRaysRenderer,
                                                          stagedEpipolarInputs, epipolarOverlappedComputeActive,
                                                          inputs.gpuFluidRenderer, inputs.visibilityBufferRenderer,
                                                          surfaceUniforms, farPlaneMeters, activeSceneViewport,
                                                          deferTranslucentFluidCullToWaveSeven && visibilityResolved)) {
            return false;
        }
        if (inputs.volumetricFogRenderer != nullptr &&
            !inputs.volumetricFogRenderer->recordIntegratePass(inputs.commandBuffer)) {
            return false;
        }
    }

    const bool preservePostTranslucentDepth =
        hasNarrowRangeFluidParticles || hasVolumetricPlumes || useTemporalSuperResolution || volumetricFogActive;
    surfaceUniforms.regionalGeometry.z = preservePostTranslucentDepth ? 1U : 0U;
    if (hasTranslucentFluid &&
        !inputs.gpuFluidRenderer->drawTranslucentFluidPass(gpuFluid::GpuFluidTranslucentPassInputs{
            .commandBuffer = inputs.commandBuffer,
            .colorTarget = activeSceneColorTarget,
            .colorTargetFormat = activeSceneColorFormat,
            .depthTarget = inputs.depthTarget,
            .depthWidthPixels = resolvedDepthWidthPixels,
            .depthHeightPixels = resolvedDepthHeightPixels,
            .surfaceClipmap = inputs.surfaceClipmap,
            .volumetricCloudNoise = inputs.volumetricCloudNoise,
            .oceanWaveFieldTextures = inputs.oceanWaveFieldTextures,
            .atmosphereLookupTextures = inputs.atmosphereLookupTextures,
            .unifiedFluidRenderer = options.enableUnifiedGpuFluidPipeline ? inputs.unifiedFluidRenderer : nullptr,
            .surfaceUniforms = &surfaceUniforms,
            .explorerView = &preparedFrame.explorerView,
            .staticMeshletIndexBuffer = inputs.adaptiveTerrainRenderer->staticPatchIndexBuffer(),
            .nearPlaneMeters = planetSurfaceCameraNearPlaneMeters,
            .farPlaneMeters = farPlaneMeters,
            .useLinearHdrPipeline = useLinearHdrPipeline,
            .preserveDepthAfterPass = preservePostTranslucentDepth,
            .viewport = activeSceneViewport ? &*activeSceneViewport : nullptr,
            .externalOpaqueColorCopyTexture = transientHandles.fluidOpaqueColorCopyTexture,
            .auroraHemisphereRadianceTexture = inputs.auroraAirglowRenderer != nullptr
                                                   ? inputs.auroraAirglowRenderer->hemisphereRadianceTextureOrFallback()
                                                   : nullptr,
            .volumetricBeerShadowBuffer = inputs.volumetricShadowMapRenderer != nullptr
                                              ? inputs.volumetricShadowMapRenderer->shadowMapStorageBuffer()
                                              : nullptr,
            .integratedVolumetricFogTexture = inputs.volumetricFogRenderer != nullptr
                                                  ? inputs.volumetricFogRenderer->integratedVolumeTextureOrFallback()
                                                  : nullptr,
            .volumetricFogApplyUniforms = inputs.volumetricFogRenderer != nullptr
                                              ? &inputs.volumetricFogRenderer->currentApplyUniforms()
                                              : nullptr,
        })) {
        return false;
    }

    // #789 Layer C: Local 3D PBF/MLS-MPM Narrow-Range Bilateral Depth Filter & Seamless Surface Composite
    // (Truong & Yuksel 2018; strictly 0.00 ms when no 3D fluid particles are active).
    if (hasNarrowRangeFluidParticles && !options.clayGeometryMode &&
        !inputs.unifiedFluidRenderer->recordNarrowRangeSurfacePasses(unifiedFluid::UnifiedFluidNarrowRangePassInputs{
            .commandBuffer = inputs.commandBuffer,
            .activeSceneColorTarget = activeSceneColorTarget,
            .colorTargetFormat = activeSceneColorFormat,
            .sceneDepthTarget = inputs.depthTarget,
            .visibilityDepthBuffer = inputs.visibilityBufferRenderer != nullptr
                                         ? inputs.visibilityBufferRenderer->visibilityDepthBuffer()
                                         : nullptr,
            .opaqueSceneColorCopyTexture = hasTranslucentFluid ? transientHandles.fluidOpaqueColorCopyTexture : nullptr,
            .atmosphereLookupTextures = inputs.atmosphereLookupTextures,
            .surfaceClipmap = inputs.surfaceClipmap,
            .cameraFrameUniforms = &cameraFrameUniforms,
            .surfaceUniforms = &surfaceUniforms,
            .verticalFieldOfViewRadians = preparedFrame.verticalFieldOfViewRadians,
            .aspectRatio = preparedFrame.aspectRatio,
            .backingWidthPixels = resolvedDepthWidthPixels,
            .backingHeightPixels = resolvedDepthHeightPixels,
            .nearPlaneMeters = planetSurfaceCameraNearPlaneMeters,
            .farPlaneMeters = farPlaneMeters,
            .useLinearHdrPipeline = useLinearHdrPipeline,
            .activeSceneViewport = activeSceneViewport,
        })) {
        return false;
    }

    // #730 Post-Translucent Underwater Beer-Lambert Spectral Extinction & 16-Step Volumetric Underwater God-Rays
    // (activates strictly when observer eye is genuinely submerged below authoritative fluid surface).
    if (visibilityResolved && !options.clayGeometryMode && options.enableUnifiedGpuFluidPipeline &&
        options.enableUnderwaterGodRays && inputs.unifiedFluidRenderer != nullptr &&
        inputs.unifiedFluidRenderer->isCameraSubmergedUnderwater() && inputs.visibilityBufferRenderer != nullptr &&
        !inputs.unifiedFluidRenderer->recordUnderwaterGodRaysPass(unifiedFluid::UnifiedFluidUnderwaterGodRaysPassInputs{
            .commandBuffer = inputs.commandBuffer,
            .activeSceneColorTarget = activeSceneColorTarget,
            .colorTargetFormat = activeSceneColorFormat,
            .visibilityDepthBuffer = inputs.visibilityBufferRenderer->visibilityDepthBuffer(),
            .oceanWaveFieldTextures = inputs.oceanWaveFieldTextures,
            .surfaceClipmap = inputs.surfaceClipmap,
            .cameraFrameUniforms = &cameraFrameUniforms,
            .surfaceUniforms = &surfaceUniforms,
            .backingWidthPixels = resolvedDepthWidthPixels,
            .backingHeightPixels = resolvedDepthHeightPixels,
            .nearPlaneMeters = planetSurfaceCameraNearPlaneMeters,
            .farPlaneMeters = farPlaneMeters,
            .useLinearHdrPipeline = useLinearHdrPipeline,
            .activeSceneViewport = activeSceneViewport,
        })) {
        return false;
    }

    // Pass 3 (Graphics): Depth-bounded single 3D trilinear hardware-blended volumetric fog apply over opaque + fluid
    // (Pass 1+2+3 are all gated off via enableVolumetricFog when cameraSubmergedUnderwater is true so #730 underwater
    // optics stay clean and temporal history resets cleanly on re-emergence).
    if (!cameraSubmergedUnderwater && inputs.volumetricFogRenderer != nullptr &&
        !inputs.volumetricFogRenderer->recordApplyPass(volumetricFogInputs)) {
        return false;
    }

    if (hasVolumetricPlumes &&
        !inputs.volumetricPlumeRenderer->drawPass(
            inputs.commandBuffer, activeSceneColorTarget, inputs.depthTarget, resolvedDepthWidthPixels,
            resolvedDepthHeightPixels, surfaceUniforms, preparedFrame.explorerView, planetSurfaceCameraNearPlaneMeters,
            farPlaneMeters, useLinearHdrPipeline, activeSceneViewport, activeDestinationColorFormat,
            inputs.volumetricShadowMapRenderer != nullptr ? inputs.volumetricShadowMapRenderer->shadowMapStorageBuffer()
                                                          : nullptr)) {
        return false;
    }

    if (asyncComputeOverlapEnabled) {
        if (epipolarOverlappedComputeActive && inputs.epipolarGodRaysRenderer != nullptr &&
            (!inputs.epipolarGodRaysRenderer->recordInterpolatePass(stagedEpipolarInputs) ||
             !inputs.epipolarGodRaysRenderer->recordCompositePass(stagedEpipolarInputs))) {
            return false;
        }
    } else if (inputs.epipolarGodRaysRenderer != nullptr) {
        if (options.enableEpipolarGodRays && !options.clayGeometryMode && visibilityResolved &&
            inputs.visibilityBufferRenderer != nullptr) {
            const epipolarGodRays::EpipolarGodRaysPassInputs epipolarInputs = buildEpipolarPassInputs();
            if (!inputs.epipolarGodRaysRenderer->recordPass(epipolarInputs)) {
                return false;
            }
        } else {
            inputs.epipolarGodRaysRenderer->resetFrameInactive();
        }
    }

    if (useTemporalSuperResolution && !inputs.temporalSuperResolutionPass->recordTemporalResolveAndSharpen(
                                          inputs.commandBuffer, temporalFramePlan, inputs.depthTarget, hdrSceneTarget,
                                          inputs.filmicPostProcess->hdrSceneFormat())) {
        return false;
    }

    if (useLinearHdrPipeline) {
        const filmicPostProcess::FilmicPostProcessParameters postProcessParameters{
            .bloomIntensity = filmicPostProcess::defaultDualKawaseBloomIntensity,
            .veilingGlareIntensity = filmicPostProcess::defaultPhysicalVeilingGlareIntensity,
            .manualExposureScale = 1.0f,
            .frameDeltaSeconds = preparedFrame.exposureFrameDeltaSeconds,
            .lookPreset = options.agxLookPreset,
            .autoExposureEnabled = options.enableGpuHistogramAutoExposure,
            .snapExposureImmediately = inputs.snapPostProcessExposure,
            .blueNoiseDitherFrameIndexOverride = options.blueNoiseDitherFrameIndexOverride,
            .displayOutputOverride = options.displayOutputOverride,
        };
        if (!inputs.filmicPostProcess->applyAndResolve(inputs.commandBuffer, inputs.colorTarget,
                                                       activeDestinationColorFormat, options.viewport,
                                                       postProcessParameters)) {
            return false;
        }
    }
    return true;
}

} // namespace derivean::render::world
