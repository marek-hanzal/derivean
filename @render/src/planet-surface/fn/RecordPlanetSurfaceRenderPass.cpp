#include "planet-surface/fn/RecordPlanetSurfaceRenderPass.hpp"

#include "archetype-fluid/service/TileFluidRenderer.hpp"
#include "cascade-shadows/service/CascadeShadowRenderer.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "hdr-bloom/service/HdrBloomPostProcess.hpp"
#include "planet-surface/fn/BuildPlanetSurfaceUniforms.hpp"
#include "planet-surface/fn/RecordSurfaceDepthAndOcclusionPasses.hpp"
#include "planet-surface/schema/PlanetSurfacePreparedFrame.hpp"
#include "planet-surface/service/AtmosphereLookupTextures.hpp"
#include "planet-surface/service/DynamicSurfaceVoxelRenderer.hpp"
#include "planet-surface/service/OceanWaveFieldTextures.hpp"
#include "planet-surface/service/PlanetSurfaceSkyRenderer.hpp"
#include "planet-surface/service/VolumetricCloudNoiseTextures.hpp"
#include "planet-surface/service/VolumetricPlumeRenderer.hpp"
#include "screen-space-occlusion/service/ScreenSpaceAmbientOcclusion.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-clipmap/service/SurfaceLightingClipmap.hpp"
#include "surface-volumetric-terrain/service/VolumetricTerrainRenderer.hpp"
#include "three-band-terrain/service/BreaklineMeshletRenderer.hpp"
#include "three-band-terrain/service/HorizonEnvelopeRenderer.hpp"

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
    return graphicsDevice != nullptr && depthWidthPixelsOut > 0U && depthHeightPixelsOut > 0U;
}

} // namespace

bool recordPlanetSurfaceRenderPasses(const PlanetSurfacePassInputs& inputs) noexcept {
    const PlanetSurfaceDrawOptions& options = *inputs.drawOptions;
    const PlanetSurfacePreparedFrame& preparedFrame = *inputs.preparedFrame;
    std::uint32_t resolvedDepthWidthPixels = 0U, resolvedDepthHeightPixels = 0U;
    const bool hdrTargetEligible =
        resolveDepthTargetExtent(inputs.graphicsDevice, options, resolvedDepthWidthPixels, resolvedDepthHeightPixels);
    SDL_GPUTexture* hdrSceneTarget =
        hdrTargetEligible
            ? inputs.hdrBloomPostProcess->prepareSceneTarget(resolvedDepthWidthPixels, resolvedDepthHeightPixels)
            : nullptr;
    const bool useLinearHdrPipeline = hdrSceneTarget != nullptr;
    PlanetSurfaceUniforms surfaceUniforms = preparedFrame.surfaceUniforms;
    PlanetSurfaceSkyUniforms skyUniforms = preparedFrame.skyUniforms;
    if (useLinearHdrPipeline) {
        surfaceUniforms.linearHdrOutput = 1.0f;
        skyUniforms.atmosphericShellParameters.w = 1.0f;
    }
    const bool hasCustomViewport = options.viewport && options.viewport->w > 0 && options.viewport->h > 0;
    const bool hasResolvedDepthExtent = resolvedDepthWidthPixels > 0U && resolvedDepthHeightPixels > 0U;
    const std::uint32_t skyViewportWidthPixels = hasCustomViewport
                                                     ? static_cast<std::uint32_t>(options.viewport->w)
                                                     : (hasResolvedDepthExtent ? resolvedDepthWidthPixels : 0U);
    const std::uint32_t skyViewportHeightPixels = hasCustomViewport
                                                      ? static_cast<std::uint32_t>(options.viewport->h)
                                                      : (hasResolvedDepthExtent ? resolvedDepthHeightPixels : 0U);
    const bool hasVolumetricTerrain =
        inputs.volumetricTerrainRenderer != nullptr && inputs.volumetricTerrainRenderer->hasDrawableBricks();
    const bool hasBreaklineMeshlets =
        inputs.breaklineMeshletRenderer != nullptr && inputs.breaklineMeshletRenderer->hasDrawableMeshlets();
    const bool hasHorizonEnvelope =
        inputs.horizonEnvelopeRenderer != nullptr && inputs.horizonEnvelopeRenderer->hasDrawableRing();
    const bool hasOpaqueFluid =
        inputs.tileFluidRenderer != nullptr && inputs.tileFluidRenderer->hasDrawableOpaqueFluidTiles();
    const bool hasTranslucentFluid = inputs.tileFluidRenderer != nullptr &&
                                     inputs.atmosphereLookupTextures != nullptr &&
                                     inputs.tileFluidRenderer->hasDrawableTranslucentFluidTiles();
    const bool hasAnyTerrainGeometry =
        hasVolumetricTerrain || hasBreaklineMeshlets || hasHorizonEnvelope || hasOpaqueFluid || hasTranslucentFluid;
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

    const bool hasDynamicVoxels =
        inputs.dynamicVoxelRenderer != nullptr && inputs.dynamicVoxelRenderer->uploadedInstanceCount() != 0U;
    const float farPlaneMeters = 4.0f * static_cast<float>(engine::surfaceExplorer::outerSurfaceChartExtentMeters);
    CascadeShadowShaderUniforms cascadeShadowUniforms{};
    if (!recordSurfaceShadowPrepassAndOcclusion(inputs, surfaceUniforms, resolvedDepthWidthPixels,
                                                resolvedDepthHeightPixels, hasVolumetricTerrain, hasDynamicVoxels,
                                                cascadeShadowUniforms)) {
        return false;
    }

    const bool hasVolumetricPlumes = inputs.volumetricPlumeRenderer->uploadedInstanceCount() != 0U;
    SDL_GPUColorTargetInfo colorTargetInformation{
        .texture = useLinearHdrPipeline ? hdrSceneTarget : inputs.colorTarget,
        .clear_color =
            useLinearHdrPipeline ? SDL_FColor{0.0f, 0.0f, 0.0f, 1.0f} : SDL_FColor{0.010f, 0.012f, 0.018f, 1.0f},
        .load_op = SDL_GPU_LOADOP_CLEAR,
        .store_op = SDL_GPU_STOREOP_STORE,
    };
    // Clear Pass-1 depth even after the GTAO depth prepass: Slang does not emit Metal [[position, invariant]], so
    // cross-pipeline FMA differences at large chart offsets reject valid GREATER_OR_EQUAL fragments, while TBDR
    // LOADOP_CLEAR avoids a DRAM depth tile load and preserves exact Pass-1 depth for sky and plume compositing.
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
    if (options.viewport && options.viewport->w > 0 && options.viewport->h > 0) {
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

    const PlanetSurfaceUniforms surfaceUniformsWithAmbientMoltenSkin =
        withAmbientMoltenSkinUniforms(surfaceUniforms, inputs.relief);
    const AtmosphereLookupSamplingUniforms sharedAtmosphereLookupUniforms =
        inputs.atmosphereLookupTextures != nullptr ? inputs.atmosphereLookupTextures->samplingUniforms()
                                                   : AtmosphereLookupSamplingUniforms{};
    const AtmosphereLookupSamplingUniforms* const sharedAtmosphereLookupPointer =
        inputs.atmosphereLookupTextures != nullptr ? &sharedAtmosphereLookupUniforms : nullptr;
    if (hasVolumetricTerrain) {
        inputs.volumetricTerrainRenderer->drawOpaque(
            renderPass, inputs.commandBuffer, surfaceUniformsWithAmbientMoltenSkin, sharedAtmosphereLookupPointer,
            preparedFrame.magmaCrustUniforms, cascadeShadowUniforms, inputs.surfaceClipmap, inputs.volumetricCloudNoise,
            inputs.atmosphereLookupTextures, inputs.cascadeShadowRenderer, inputs.screenSpaceOcclusion,
            useLinearHdrPipeline);
    }
    if (hasBreaklineMeshlets) {
        inputs.breaklineMeshletRenderer->drawOpaque(
            renderPass, inputs.commandBuffer, surfaceUniformsWithAmbientMoltenSkin, sharedAtmosphereLookupPointer,
            preparedFrame.magmaCrustUniforms, cascadeShadowUniforms, inputs.surfaceClipmap, inputs.volumetricCloudNoise,
            inputs.atmosphereLookupTextures, inputs.cascadeShadowRenderer, inputs.screenSpaceOcclusion,
            useLinearHdrPipeline);
    }
    if (hasHorizonEnvelope) {
        inputs.horizonEnvelopeRenderer->drawOpaque(
            renderPass, inputs.commandBuffer, surfaceUniformsWithAmbientMoltenSkin, sharedAtmosphereLookupPointer,
            preparedFrame.magmaCrustUniforms, inputs.surfaceClipmap, inputs.volumetricCloudNoise,
            inputs.atmosphereLookupTextures, useLinearHdrPipeline);
    }
    if (hasOpaqueFluid) {
        inputs.tileFluidRenderer->drawOpaque(renderPass, inputs.commandBuffer, surfaceUniformsWithAmbientMoltenSkin,
                                             sharedAtmosphereLookupPointer, preparedFrame.magmaCrustUniforms,
                                             cascadeShadowUniforms, inputs.surfaceClipmap, inputs.volumetricCloudNoise,
                                             inputs.atmosphereLookupTextures, inputs.cascadeShadowRenderer,
                                             inputs.screenSpaceOcclusion, useLinearHdrPipeline);
    }
    if (hasDynamicVoxels) {
        inputs.dynamicVoxelRenderer->draw(renderPass, inputs.commandBuffer, surfaceUniforms, cascadeShadowUniforms,
                                          inputs.cascadeShadowRenderer, inputs.screenSpaceOcclusion,
                                          useLinearHdrPipeline);
    }
    if (inputs.skyRenderer != nullptr) {
        inputs.skyRenderer->drawComposite(renderPass, inputs.commandBuffer, skyUniforms, *inputs.skyTextures,
                                          useLinearHdrPipeline);
    }
    SDL_EndGPURenderPass(renderPass);

    if (hasTranslucentFluid &&
        !inputs.tileFluidRenderer->drawTranslucentPass(
            inputs.commandBuffer, useLinearHdrPipeline ? hdrSceneTarget : inputs.colorTarget,
            useLinearHdrPipeline ? hdrSceneTextureFormat : inputs.swapchainFormat, inputs.depthTarget,
            resolvedDepthWidthPixels, resolvedDepthHeightPixels, *inputs.surfaceClipmap, *inputs.volumetricCloudNoise,
            *inputs.oceanWaveFieldTextures, *inputs.atmosphereLookupTextures, surfaceUniformsWithAmbientMoltenSkin,
            preparedFrame.explorerView, 0.06f, farPlaneMeters, useLinearHdrPipeline,
            options.viewport ? &*options.viewport : nullptr)) {
        return false;
    }

    if (hasVolumetricPlumes &&
        !inputs.volumetricPlumeRenderer->drawPass(
            inputs.commandBuffer, useLinearHdrPipeline ? hdrSceneTarget : inputs.colorTarget, inputs.depthTarget,
            resolvedDepthWidthPixels, resolvedDepthHeightPixels, surfaceUniforms, preparedFrame.explorerView, 0.06f,
            farPlaneMeters, useLinearHdrPipeline, options.viewport)) {
        return false;
    }

    if (useLinearHdrPipeline &&
        !inputs.hdrBloomPostProcess->applyBloomAndResolve(inputs.commandBuffer, inputs.colorTarget,
                                                          inputs.swapchainFormat, options.viewport)) {
        return false;
    }
    return true;
}

} // namespace derivean::render::world
