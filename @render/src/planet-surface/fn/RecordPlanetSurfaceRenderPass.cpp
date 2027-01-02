// Cohesive pass-recording unit (730 lines): sequences TSR/DRS frame planning, HDR target preparation, sky/atmosphere
// lookup updates, horizon panorama slice updates, internal-resolution visibility/Hi-Z passes, Virtual Shadow Maps,
// contact shadows/bent normals, Visibility Bitmask AO + micro-bounce, deferred shading, sky, horizon panorama
// composite, translucent fluid, volumetric plumes, Yusov epipolar god rays, native-resolution TSR resolve + RCAS
// sharpening, and filmic post-processing.
#include "planet-surface/fn/RecordPlanetSurfaceRenderPass.hpp"

#include "contact-shadows/service/ContactShadowsRenderer.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "epipolar-god-rays/service/EpipolarGodRaysRenderer.hpp"
#include "filmic-post-process/service/FilmicPostProcess.hpp"
#include "gpu-fluid/service/GpuFluidRenderer.hpp"
#include "horizon-panorama/service/HorizonPanoramaRenderer.hpp"
#include "planet-surface/constant/PlanetSurfaceCameraConstants.hpp"
#include "planet-surface/fn/BuildPlanetSurfaceRenderGraph.hpp"
#include "planet-surface/fn/BuildPlanetSurfaceUniforms.hpp"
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
#include "virtual-shadow-maps/service/VirtualShadowMapRenderer.hpp"
#include "virtual-terrain-texturing/service/VirtualTerrainTexturingRenderer.hpp"
#include "visibility-bitmask-occlusion/service/VisibilityBitmaskOcclusionRenderer.hpp"
#include "visibility-buffer/fn/BuildVisibilityCameraFrameUniforms.hpp"
#include "visibility-buffer/service/VisibilityBufferRenderer.hpp"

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
    const PlanetSurfacePassInputs& inputs, const PlanetSurfaceUniforms& surfaceUniforms,
    const AtmosphereLookupSamplingUniforms& resolvedLookup) noexcept {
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
    const bool observerAboveCloudBase = cloudCoverage > 1.0e-4f && observerAltitudeMeters > (cloudBaseMeters - 200.0f);
    const float cirrusAltitudeMeters =
        surfaceUniforms.atmosphericOptics.highCirrusAltitudeOpticalDepthCoverageAndAsymmetry.x;
    const float cirrusCoverage = surfaceUniforms.atmosphericOptics.highCirrusAltitudeOpticalDepthCoverageAndAsymmetry.z;
    const bool observerAboveCirrus =
        cirrusCoverage > 1.0e-4f && observerAltitudeMeters > (cirrusAltitudeMeters - 200.0f);
    return !observerAboveCloudBase && !observerAboveCirrus;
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

    if (inputs.atmosphereLookupTextures != nullptr &&
        !inputs.atmosphereLookupTextures->prepareFrame(
            inputs.commandBuffer, preparedFrame, *inputs.volumetricCloudNoise, resolvedDepthWidthPixels,
            resolvedDepthHeightPixels, activeSceneViewport, hasAnyTerrainGeometry)) {
        return false;
    }

    const AtmosphereLookupSamplingUniforms sharedAtmosphereLookupUniforms =
        inputs.atmosphereLookupTextures != nullptr ? inputs.atmosphereLookupTextures->samplingUniforms()
                                                   : AtmosphereLookupSamplingUniforms{};
    if (!options.clayGeometryMode && inputs.horizonPanoramaRenderer != nullptr &&
        inputs.sparseSignedDistanceRenderer != nullptr &&
        inputs.sparseSignedDistanceRenderer->hasValidColumnContextClipmap()) {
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
                sparseSdf.activeFrameIdentity(), horizonDirtyRingMask, options.allowProgressiveChunkStreaming)) {
            return false;
        }
    }

    const visibilityBuffer::VisibilityCameraFrameUniforms cameraFrameUniforms =
        visibilityBuffer::buildVisibilityCameraFrameUniforms(
            preparedFrame.explorerView, preparedFrame.cameraViewUp, preparedFrame.verticalFieldOfViewRadians,
            preparedFrame.aspectRatio, planetSurfaceCameraNearPlaneMeters, farPlaneMeters, resolvedDepthWidthPixels,
            resolvedDepthHeightPixels, activeSceneViewport,
            useTemporalSuperResolution ? temporalFramePlan.jitterNormalizedDeviceCoordinates : glm::vec2{0.0f, 0.0f});

    bool visibilityResolved = false;
    if (!recordSurfaceVisibilityPasses(inputs, surfaceUniforms, cameraFrameUniforms, resolvedDepthWidthPixels,
                                       resolvedDepthHeightPixels, activeSceneViewport, hasOpaqueTerrain, hasOpaqueFluid,
                                       hasDynamicVoxels, transientHandles, visibilityResolved)) {
        return false;
    }

    if (inputs.virtualShadowMapRenderer != nullptr) {
        if (visibilityResolved && hasOpaqueTerrain && inputs.visibilityBufferRenderer != nullptr &&
            inputs.adaptiveTerrainRenderer != nullptr) {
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
        } else {
            inputs.virtualShadowMapRenderer->resetFrameInactive();
        }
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

    bool contactShadowsActive = false;
    if (visibilityResolved && inputs.visibilityBufferRenderer != nullptr && inputs.contactShadowsRenderer != nullptr &&
        options.enableScreenSpaceContactShadows) {
        if (!inputs.contactShadowsRenderer->recordPass(
                inputs.commandBuffer, inputs.visibilityBufferRenderer->visibilityDepthBuffer(),
                inputs.visibilityBufferRenderer->resources().resolvedSurfaceBuffer, cameraFrameUniforms,
                surfaceUniforms, true, true)) {
            return false;
        }
        contactShadowsActive = true;
    }

    const bool useFastFroxelPipeline =
        visibilityResolved &&
        selectFastFroxelDeferredShadingPipeline(inputs, surfaceUniforms, sharedAtmosphereLookupUniforms);
    const bool proceduralPbrCacheReady = inputs.proceduralPbrTextureCache != nullptr &&
                                         inputs.proceduralPbrTextureCache->cacheUniforms().cacheStatusAndCounts.x != 0U;
    const bool variableRateShadingActive = options.enableVariableRateShading && visibilityResolved &&
                                           useLinearHdrPipeline && useFastFroxelPipeline && !options.clayGeometryMode &&
                                           proceduralPbrCacheReady;
    if (visibilityResolved && inputs.visibilityBufferRenderer != nullptr) {
        const SurfaceFrameIdentity currentFrameIdentity = resolveTemporalSurfaceFrameIdentity(
            inputs.sparseSignedDistanceRenderer, preparedFrame, unjitteredSurfaceUniforms);
        const glm::vec3 currentEyeProjectedMeters{unjitteredSurfaceUniforms.eyeMetersAndRadius};
        const glm::vec3 currentCameraLookUnit = glm::normalize(glm::vec3(preparedFrame.explorerView.look));
        const bool useTemporalMotionHistory = useTemporalSuperResolution && temporalFramePlan.historyValid;
        const bool useVisibilityMotionHistory =
            !useTemporalMotionHistory && inputs.visibilityBufferRenderer->hasValidPreviousCameraMotion(
                                             currentFrameIdentity, currentEyeProjectedMeters, currentCameraLookUnit);
        const glm::mat4 previousUnjitteredViewProjection =
            useTemporalMotionHistory ? temporalFramePlan.previousUnjitteredViewProjection
                                     : (useVisibilityMotionHistory
                                            ? inputs.visibilityBufferRenderer->previousCameraUnjitteredViewProjection()
                                            : unjitteredSurfaceUniforms.viewProjection);
        const glm::vec3 cameraDisplacementProjectedMeters =
            useTemporalMotionHistory
                ? temporalFramePlan.cameraDisplacementProjectedMeters
                : (useVisibilityMotionHistory ? (currentEyeProjectedMeters -
                                                 inputs.visibilityBufferRenderer->previousCameraEyeProjectedMeters())
                                              : glm::vec3{0.0f, 0.0f, 0.0f});
        const visibilityBuffer::VariableRateShadingClassificationInputs variableRateInputs{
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
            if (!inputs.visibilityBitmaskOcclusionRenderer->recordPass(bitmaskInputs)) {
                return false;
            }
            visibilityBitmaskOcclusionActive = true;
        } else {
            inputs.visibilityBitmaskOcclusionRenderer->resetFrameInactive();
        }
    }
    bool radianceCascadesActive = false;
    if (inputs.radianceCascadesRenderer != nullptr) {
        if (visibilityResolved && inputs.visibilityBufferRenderer != nullptr && options.enableRadianceCascades &&
            !options.clayGeometryMode) {
            const SurfaceFrameIdentity currentFrameIdentity = resolveTemporalSurfaceFrameIdentity(
                inputs.sparseSignedDistanceRenderer, preparedFrame, surfaceUniforms);
            const bool surfaceClipmapReady = inputs.surfaceClipmap != nullptr &&
                                             inputs.surfaceClipmap->hasBakedLighting() &&
                                             inputs.surfaceClipmap->heightRadianceTexture() != nullptr &&
                                             inputs.surfaceClipmap->sampler() != nullptr;
            const radianceCascades::RadianceCascadesPassInputs cascadeInputs{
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
            if (!inputs.radianceCascadesRenderer->recordPass(cascadeInputs)) {
                return false;
            }
            radianceCascadesActive = true;
        } else {
            inputs.radianceCascadesRenderer->resetFrameInactive();
        }
    }
    surfaceUniforms.regionalGeometry.x = (contactShadowsActive ? 1U : 0U) |
                                         (visibilityBitmaskOcclusionActive ? 2U : 0U) |
                                         (radianceCascadesActive ? 4U : 0U);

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
    };

    // Pass 18: Shade 2x2 coarse VRS tiles at half resolution (4x fewer shading evaluations) into the Render-Graph
    // aliased CoarseVrsRadiance texture before the main deferred + sky render pass.
    if (variableRateShadingActive && inputs.visibilityBufferRenderer != nullptr) {
        if (!inputs.visibilityBufferRenderer->recordCoarseVariableRateShadingPass(
                inputs.commandBuffer, cameraFrameUniforms, surfaceUniforms, deferredShadingBindings)) {
            return false;
        }
    }

    // Prepare the half-resolution atmospheric sky layer immediately before the deferred composite render pass so its
    // transient inscatter target aliases cleanly after VisibilityBitmaskRaw and RadianceCascadesSceneProxy complete.
    if (inputs.skyRenderer != nullptr && hasAtmosphere &&
        !inputs.skyRenderer->prepareAtmosphereLayer(
            inputs.commandBuffer, skyUniforms, *inputs.volumetricCloudNoise, skyViewportWidthPixels,
            skyViewportHeightPixels, hasAnyTerrainGeometry, transientHandles.skyAtmosphereInscatterTexture)) {
        return false;
    }

    const bool hasVolumetricPlumes = inputs.volumetricPlumeRenderer->uploadedInstanceCount() != 0U;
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
        .store_op = (hasTranslucentFluid || hasVolumetricPlumes || useTemporalSuperResolution)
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
        inputs.skyRenderer->drawComposite(renderPass, inputs.commandBuffer, skyUniforms, *inputs.skyTextures,
                                          useLinearHdrPipeline, activeDestinationColorFormat);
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

    const bool preservePostTranslucentDepth = hasVolumetricPlumes || useTemporalSuperResolution;
    surfaceUniforms.regionalGeometry.z = preservePostTranslucentDepth ? 1U : 0U;
    if (hasTranslucentFluid &&
        !inputs.gpuFluidRenderer->drawTranslucentFluidPass(gpuFluid::GpuFluidTranslucentPassInputs{
            .commandBuffer = inputs.commandBuffer,
            .colorTarget = activeSceneColorTarget,
            .colorTargetFormat =
                useLinearHdrPipeline ? inputs.filmicPostProcess->hdrSceneFormat() : activeDestinationColorFormat,
            .depthTarget = inputs.depthTarget,
            .depthWidthPixels = resolvedDepthWidthPixels,
            .depthHeightPixels = resolvedDepthHeightPixels,
            .surfaceClipmap = inputs.surfaceClipmap,
            .volumetricCloudNoise = inputs.volumetricCloudNoise,
            .oceanWaveFieldTextures = inputs.oceanWaveFieldTextures,
            .atmosphereLookupTextures = inputs.atmosphereLookupTextures,
            .surfaceUniforms = &surfaceUniforms,
            .explorerView = &preparedFrame.explorerView,
            .staticMeshletIndexBuffer = inputs.adaptiveTerrainRenderer->staticPatchIndexBuffer(),
            .nearPlaneMeters = planetSurfaceCameraNearPlaneMeters,
            .farPlaneMeters = farPlaneMeters,
            .useLinearHdrPipeline = useLinearHdrPipeline,
            .preserveDepthAfterPass = preservePostTranslucentDepth,
            .viewport = activeSceneViewport ? &*activeSceneViewport : nullptr,
            .externalOpaqueColorCopyTexture = transientHandles.fluidOpaqueColorCopyTexture,
        })) {
        return false;
    }

    if (hasVolumetricPlumes &&
        !inputs.volumetricPlumeRenderer->drawPass(
            inputs.commandBuffer, activeSceneColorTarget, inputs.depthTarget, resolvedDepthWidthPixels,
            resolvedDepthHeightPixels, surfaceUniforms, preparedFrame.explorerView, planetSurfaceCameraNearPlaneMeters,
            farPlaneMeters, useLinearHdrPipeline, activeSceneViewport, activeDestinationColorFormat)) {
        return false;
    }

    if (inputs.epipolarGodRaysRenderer != nullptr) {
        if (options.enableEpipolarGodRays && !options.clayGeometryMode && visibilityResolved &&
            inputs.visibilityBufferRenderer != nullptr) {
            const bool virtualShadowActive = inputs.virtualShadowMapRenderer != nullptr &&
                                             inputs.virtualShadowMapRenderer->isActiveForCurrentFrame();
            const bool surfaceClipmapActive =
                inputs.surfaceClipmap != nullptr && inputs.surfaceClipmap->heightEmissionTexture() != nullptr;
            const bool transmittanceLookupActive =
                inputs.atmosphereLookupTextures != nullptr &&
                inputs.atmosphereLookupTextures->directTransmittanceTexture() != nullptr &&
                sharedAtmosphereLookupUniforms.aerialRangeAndLookupFlags.w > 0.5f;
            const epipolarGodRays::EpipolarGodRaysPassInputs epipolarInputs{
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
            };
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
