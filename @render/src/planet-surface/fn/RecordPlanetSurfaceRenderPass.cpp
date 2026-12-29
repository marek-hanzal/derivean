#include "planet-surface/fn/RecordPlanetSurfaceRenderPass.hpp"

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
#include "terrain-tile-manager/service/TerrainTileManager.hpp"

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
    PlanetSurfaceUniforms surfaceUniforms = withAmbientMoltenSkinUniforms(preparedFrame.surfaceUniforms, inputs.relief);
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
    const bool hasOpaqueTerrain =
        inputs.terrainTileManager != nullptr && inputs.terrainTileManager->hasDrawableOpaqueTiles();
    const bool hasTranslucentFluid = inputs.terrainTileManager != nullptr &&
                                     inputs.atmosphereLookupTextures != nullptr &&
                                     inputs.terrainTileManager->hasDrawableTranslucentFluidTiles();
    const bool hasDynamicVoxels =
        inputs.dynamicVoxelRenderer != nullptr && inputs.dynamicVoxelRenderer->uploadedInstanceCount() != 0U;
    const bool hasAnyTerrainGeometry = hasOpaqueTerrain || hasTranslucentFluid || hasDynamicVoxels;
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

    const float farPlaneMeters = 4.0f * static_cast<float>(engine::surfaceExplorer::outerSurfaceChartExtentMeters);
    CascadeShadowShaderUniforms cascadeShadowUniforms{};
    bool depthPrepassExecuted = false;
    if (!recordSurfaceShadowPrepassAndOcclusion(inputs, surfaceUniforms, resolvedDepthWidthPixels,
                                                resolvedDepthHeightPixels, hasDynamicVoxels, cascadeShadowUniforms,
                                                depthPrepassExecuted)) {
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
    // Reuse the reversed-Z camera depth prepass via LOADOP_LOAD + COMPAREOP_EQUAL (with -fpreserve-invariance on Metal
    // vertex shaders) so Early-Z locks Pass-1 opaque shading overdraw strictly to 1.00x with zero duplicate
    // rasterization.
    SDL_GPUDepthStencilTargetInfo depthTargetInformation{
        .texture = inputs.depthTarget,
        .clear_depth = 0.0f,
        .load_op = depthPrepassExecuted ? SDL_GPU_LOADOP_LOAD : SDL_GPU_LOADOP_CLEAR,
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

    const AtmosphereLookupSamplingUniforms sharedAtmosphereLookupUniforms =
        inputs.atmosphereLookupTextures != nullptr ? inputs.atmosphereLookupTextures->samplingUniforms()
                                                   : AtmosphereLookupSamplingUniforms{};
    const AtmosphereLookupSamplingUniforms* const sharedAtmosphereLookupPointer =
        inputs.atmosphereLookupTextures != nullptr ? &sharedAtmosphereLookupUniforms : nullptr;
    if (hasOpaqueTerrain) {
        inputs.terrainTileManager->drawOpaque(renderPass, inputs.commandBuffer, surfaceUniforms,
                                              sharedAtmosphereLookupPointer, preparedFrame.magmaCrustUniforms,
                                              cascadeShadowUniforms, inputs.surfaceClipmap, inputs.volumetricCloudNoise,
                                              inputs.atmosphereLookupTextures, inputs.cascadeShadowRenderer,
                                              inputs.screenSpaceOcclusion, useLinearHdrPipeline, depthPrepassExecuted);
    }
    if (hasDynamicVoxels) {
        inputs.dynamicVoxelRenderer->draw(
            renderPass, inputs.commandBuffer, surfaceUniforms, sharedAtmosphereLookupPointer, cascadeShadowUniforms,
            inputs.cascadeShadowRenderer, inputs.screenSpaceOcclusion, inputs.volumetricCloudNoise,
            inputs.atmosphereLookupTextures, useLinearHdrPipeline, depthPrepassExecuted);
    }
    if (inputs.skyRenderer != nullptr) {
        inputs.skyRenderer->drawComposite(renderPass, inputs.commandBuffer, skyUniforms, *inputs.skyTextures,
                                          useLinearHdrPipeline);
    }
    SDL_EndGPURenderPass(renderPass);

    surfaceUniforms.regionalGeometry.z = hasVolumetricPlumes ? 1U : 0U;
    if (hasTranslucentFluid &&
        !inputs.terrainTileManager->drawTranslucentFluidPass(terrainTileManager::TerrainTileTranslucentPassInputs{
            .commandBuffer = inputs.commandBuffer,
            .colorTarget = useLinearHdrPipeline ? hdrSceneTarget : inputs.colorTarget,
            .colorTargetFormat = useLinearHdrPipeline ? hdrSceneTextureFormat : inputs.swapchainFormat,
            .depthTarget = inputs.depthTarget,
            .depthWidthPixels = resolvedDepthWidthPixels,
            .depthHeightPixels = resolvedDepthHeightPixels,
            .surfaceClipmap = inputs.surfaceClipmap,
            .volumetricCloudNoise = inputs.volumetricCloudNoise,
            .oceanWaveFieldTextures = inputs.oceanWaveFieldTextures,
            .atmosphereLookupTextures = inputs.atmosphereLookupTextures,
            .surfaceUniforms = &surfaceUniforms,
            .explorerView = &preparedFrame.explorerView,
            .nearPlaneMeters = 0.06f,
            .farPlaneMeters = farPlaneMeters,
            .useLinearHdrPipeline = useLinearHdrPipeline,
            .viewport = options.viewport ? &*options.viewport : nullptr,
        })) {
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
