// Cohesive pass-recording unit (333 lines): sequences HDR target preparation, sky/atmosphere lookup updates,
// horizon panorama slice updates, visibility/Hi-Z passes, Virtual Shadow Maps, contact shadows/bent normals, deferred
// shading, sky, horizon panorama composite, translucent fluid, plumes, and filmic post-processing.
#include "planet-surface/fn/RecordPlanetSurfaceRenderPass.hpp"

#include "contact-shadows/service/ContactShadowsRenderer.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "filmic-post-process/service/FilmicPostProcess.hpp"
#include "gpu-fluid/service/GpuFluidRenderer.hpp"
#include "horizon-panorama/service/HorizonPanoramaRenderer.hpp"
#include "planet-surface/constant/PlanetSurfaceCameraConstants.hpp"
#include "planet-surface/fn/BuildPlanetSurfaceUniforms.hpp"
#include "planet-surface/fn/RecordSurfaceVisibilityPasses.hpp"
#include "planet-surface/schema/PlanetSurfacePreparedFrame.hpp"
#include "planet-surface/service/AtmosphereLookupTextures.hpp"
#include "planet-surface/service/DynamicSurfaceVoxelRenderer.hpp"
#include "planet-surface/service/OceanWaveFieldTextures.hpp"
#include "planet-surface/service/PlanetSurfaceSkyRenderer.hpp"
#include "planet-surface/service/VolumetricCloudNoiseTextures.hpp"
#include "planet-surface/service/VolumetricPlumeRenderer.hpp"
#include "procedural-pbr-cache/service/ProceduralPbrTextureCache.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "surface-chart/constant/SurfaceChartResolution.hpp"
#include "surface-clipmap/service/SurfaceLightingClipmap.hpp"
#include "virtual-shadow-maps/service/VirtualShadowMapRenderer.hpp"
#include "visibility-buffer/fn/BuildVisibilityCameraFrameUniforms.hpp"
#include "visibility-buffer/service/VisibilityBufferRenderer.hpp"

#include <cstdint>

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

} // namespace

bool recordPlanetSurfaceRenderPasses(const PlanetSurfacePassInputs& inputs) noexcept {
    const PlanetSurfaceDrawOptions& options = *inputs.drawOptions;
    const PlanetSurfacePreparedFrame& preparedFrame = *inputs.preparedFrame;
    std::uint32_t resolvedDepthWidthPixels = 0U, resolvedDepthHeightPixels = 0U;
    const bool hdrTargetEligible =
        resolveDepthTargetExtent(inputs.graphicsDevice, options, resolvedDepthWidthPixels, resolvedDepthHeightPixels);
    SDL_GPUTexture* hdrSceneTarget =
        (hdrTargetEligible && inputs.filmicPostProcess != nullptr)
            ? inputs.filmicPostProcess->prepareSceneTarget(resolvedDepthWidthPixels, resolvedDepthHeightPixels)
            : nullptr;
    const bool useLinearHdrPipeline = hdrSceneTarget != nullptr;
    PlanetSurfaceUniforms surfaceUniforms = withAmbientMoltenSkinUniforms(preparedFrame.surfaceUniforms, inputs.relief);
    PlanetSurfaceSkyUniforms skyUniforms = preparedFrame.skyUniforms;
    if (useLinearHdrPipeline) {
        surfaceUniforms.linearHdrOutput = 1.0f;
        skyUniforms.atmosphericShellParameters.w = 1.0f;
    }
    const float farPlaneMeters = 4.0f * static_cast<float>(engine::surfaceExplorer::outerSurfaceChartExtentMeters);

    const bool hasCustomViewport = options.viewport && options.viewport->w > 0 && options.viewport->h > 0;
    const bool hasResolvedDepthExtent = resolvedDepthWidthPixels > 0U && resolvedDepthHeightPixels > 0U;
    const std::uint32_t skyViewportWidthPixels = hasCustomViewport
                                                     ? static_cast<std::uint32_t>(options.viewport->w)
                                                     : (hasResolvedDepthExtent ? resolvedDepthWidthPixels : 0U);
    const std::uint32_t skyViewportHeightPixels = hasCustomViewport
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
    if (inputs.skyRenderer != nullptr && skyUniforms.atmosphericShellParameters.x > 0.0f &&
        !inputs.skyRenderer->prepareAtmosphereLayer(inputs.commandBuffer, skyUniforms, *inputs.volumetricCloudNoise,
                                                    skyViewportWidthPixels, skyViewportHeightPixels,
                                                    hasAnyTerrainGeometry)) {
        return false;
    }
    if (inputs.atmosphereLookupTextures != nullptr &&
        !inputs.atmosphereLookupTextures->prepareFrame(
            inputs.commandBuffer, preparedFrame, *inputs.volumetricCloudNoise, resolvedDepthWidthPixels,
            resolvedDepthHeightPixels, options.viewport, hasAnyTerrainGeometry)) {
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
                inputs.commandBuffer, surfaceUniforms, sparseSdf.activeGridUniforms(),
                sparseSdf.columnContextClipmapBuffer(), directTransmittance, sharedAtmosphereLookupUniforms,
                sparseSdf.activeFrameIdentity(), horizonDirtyRingMask, options.allowProgressiveChunkStreaming)) {
            return false;
        }
    }

    const visibilityBuffer::VisibilityCameraFrameUniforms cameraFrameUniforms =
        visibilityBuffer::buildVisibilityCameraFrameUniforms(
            preparedFrame.explorerView, preparedFrame.cameraViewUp, preparedFrame.verticalFieldOfViewRadians,
            preparedFrame.aspectRatio, planetSurfaceCameraNearPlaneMeters, farPlaneMeters, resolvedDepthWidthPixels,
            resolvedDepthHeightPixels, options.viewport);

    bool visibilityResolved = false;
    if (!recordSurfaceVisibilityPasses(inputs, surfaceUniforms, cameraFrameUniforms, resolvedDepthWidthPixels,
                                       resolvedDepthHeightPixels, hasOpaqueTerrain, hasOpaqueFluid, hasDynamicVoxels,
                                       visibilityResolved)) {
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
                    inputs.commandBuffer, cameraFrameUniforms, surfaceUniforms, currentFrameIdentity, inputs.relief,
                    inputs.visibilityBufferRenderer->visibilityDepthBuffer(), *inputs.adaptiveTerrainRenderer,
                    options.allowProgressiveChunkStreaming)) {
                return false;
            }
        } else {
            inputs.virtualShadowMapRenderer->resetFrameInactive();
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
    surfaceUniforms.regionalGeometry.x = contactShadowsActive ? 1U : 0U;

    const bool hasVolumetricPlumes = inputs.volumetricPlumeRenderer->uploadedInstanceCount() != 0U;
    SDL_GPUColorTargetInfo colorTargetInformation{
        .texture = useLinearHdrPipeline ? hdrSceneTarget : inputs.colorTarget,
        .clear_color =
            useLinearHdrPipeline ? SDL_FColor{0.0f, 0.0f, 0.0f, 1.0f} : SDL_FColor{0.010f, 0.012f, 0.018f, 1.0f},
        .load_op = SDL_GPU_LOADOP_CLEAR,
        .store_op = SDL_GPU_STOREOP_STORE,
    };
    SDL_GPUDepthStencilTargetInfo depthTargetInformation{
        .texture = inputs.depthTarget,
        .clear_depth = 0.0f,
        .load_op = SDL_GPU_LOADOP_CLEAR,
        .store_op = (hasTranslucentFluid || hasVolumetricPlumes) ? SDL_GPU_STOREOP_STORE : SDL_GPU_STOREOP_DONT_CARE,
    };
    SDL_GPURenderPass* renderPass =
        SDL_BeginGPURenderPass(inputs.commandBuffer, &colorTargetInformation, 1U, &depthTargetInformation);
    if (renderPass == nullptr) {
        return false;
    }
    if (hasCustomViewport) {
        const SDL_Rect& viewportRectangle = *options.viewport;
        const SDL_GPUViewport gpuViewport{static_cast<float>(viewportRectangle.x),
                                          static_cast<float>(viewportRectangle.y),
                                          static_cast<float>(viewportRectangle.w),
                                          static_cast<float>(viewportRectangle.h),
                                          0.0f,
                                          1.0f};
        SDL_SetGPUViewport(renderPass, &gpuViewport);
        SDL_SetGPUScissor(renderPass, &viewportRectangle);
    }

    const AtmosphereLookupSamplingUniforms* const sharedAtmosphereLookupPointer =
        inputs.atmosphereLookupTextures != nullptr ? &sharedAtmosphereLookupUniforms : nullptr;
    if (visibilityResolved && inputs.visibilityBufferRenderer != nullptr) {
        const bool useFastFroxelPipeline =
            selectFastFroxelDeferredShadingPipeline(inputs, surfaceUniforms, sharedAtmosphereLookupUniforms);
        inputs.visibilityBufferRenderer->recordDeferredSurfaceShadingDraw(
            renderPass, inputs.commandBuffer, cameraFrameUniforms, surfaceUniforms,
            visibilityBuffer::DeferredSurfaceShadingBindings{
                .atmosphereLookupUniforms = sharedAtmosphereLookupPointer,
                .surfaceClipmap = inputs.surfaceClipmap,
                .volumetricCloudNoise = inputs.volumetricCloudNoise,
                .atmosphereLookupTextures = inputs.atmosphereLookupTextures,
                .sparseSignedDistanceRenderer = inputs.sparseSignedDistanceRenderer,
                .proceduralPbrTextureCache = inputs.proceduralPbrTextureCache,
                .virtualShadowMapRenderer = inputs.virtualShadowMapRenderer,
                .contactShadowsRenderer = contactShadowsActive ? inputs.contactShadowsRenderer : nullptr,
            },
            useLinearHdrPipeline, useFastFroxelPipeline);
    }
    if (inputs.skyRenderer != nullptr) {
        inputs.skyRenderer->drawComposite(renderPass, inputs.commandBuffer, skyUniforms, *inputs.skyTextures,
                                          useLinearHdrPipeline);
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
                                                      useLinearHdrPipeline);
    }
    SDL_EndGPURenderPass(renderPass);

    const bool preservePostTranslucentDepth = hasVolumetricPlumes;
    surfaceUniforms.regionalGeometry.z = preservePostTranslucentDepth ? 1U : 0U;
    if (hasTranslucentFluid &&
        !inputs.gpuFluidRenderer->drawTranslucentFluidPass(gpuFluid::GpuFluidTranslucentPassInputs{
            .commandBuffer = inputs.commandBuffer,
            .colorTarget = useLinearHdrPipeline ? hdrSceneTarget : inputs.colorTarget,
            .colorTargetFormat =
                useLinearHdrPipeline ? filmicPostProcess::hdrSceneTextureFormat : inputs.swapchainFormat,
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
            .viewport = options.viewport ? &*options.viewport : nullptr,
        })) {
        return false;
    }

    if (hasVolumetricPlumes &&
        !inputs.volumetricPlumeRenderer->drawPass(
            inputs.commandBuffer, useLinearHdrPipeline ? hdrSceneTarget : inputs.colorTarget, inputs.depthTarget,
            resolvedDepthWidthPixels, resolvedDepthHeightPixels, surfaceUniforms, preparedFrame.explorerView,
            planetSurfaceCameraNearPlaneMeters, farPlaneMeters, useLinearHdrPipeline, options.viewport)) {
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
        };
        if (!inputs.filmicPostProcess->applyAndResolve(inputs.commandBuffer, inputs.colorTarget, inputs.swapchainFormat,
                                                       options.viewport, postProcessParameters)) {
            return false;
        }
    }
    return true;
}

} // namespace derivean::render::world
