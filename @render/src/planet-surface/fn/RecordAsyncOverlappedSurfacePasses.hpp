#pragma once

#include "contact-shadows/service/ContactShadowsRenderer.hpp"
#include "epipolar-god-rays/service/EpipolarGodRaysRenderer.hpp"
#include "gpu-fluid/service/GpuFluidRenderer.hpp"
#include "planet-surface/constant/PlanetSurfaceCameraConstants.hpp"
#include "planet-surface/schema/AtmosphereLookupUniforms.hpp"
#include "planet-surface/schema/PlanetSurfacePassInputs.hpp"
#include "planet-surface/schema/PlanetSurfacePreparedFrame.hpp"
#include "planet-surface/schema/PlanetSurfaceTransientResources.hpp"
#include "planet-surface/service/AtmosphereLookupTextures.hpp"
#include "planet-surface/service/PlanetSurfaceSkyRenderer.hpp"
#include "radiance-cascades/service/RadianceCascadesRenderer.hpp"
#include "sparse-sdf/service/SparseSignedDistanceRenderer.hpp"
#include "surface-clipmap/service/SurfaceLightingClipmap.hpp"
#include "virtual-shadow-maps/service/VirtualShadowMapRenderer.hpp"
#include "virtual-terrain-texturing/service/VirtualTerrainTexturingRenderer.hpp"
#include "visibility-bitmask-occlusion/service/VisibilityBitmaskOcclusionRenderer.hpp"
#include "visibility-buffer/service/VisibilityBufferRenderer.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstdint>
#include <optional>

namespace derivean::render::world {

// Dispatches ContactShadows (RW texture slot 0) and ResetDeferredTileClassification (RW buffer slot 0) inside a
// single barrier-free SDL_GPUComputePass whenever both are active (disjoint RW texture vs RW buffer binding tables).
[[nodiscard]] inline bool recordMergedContactShadowsAndTileResetWave(
    SDL_GPUCommandBuffer* commandBuffer, visibilityBuffer::VisibilityBufferRenderer* visibilityBufferRenderer,
    contactShadows::ContactShadowsRenderer* contactShadowsRenderer,
    const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms,
    const PlanetSurfaceUniforms& surfaceUniforms, bool enableContactShadows, bool& contactShadowsActiveOut,
    bool& deferredTileResetCompletedOut) noexcept {
    contactShadowsActiveOut = false;
    deferredTileResetCompletedOut = false;
    if (commandBuffer == nullptr || visibilityBufferRenderer == nullptr) {
        return true;
    }

    contactShadows::ContactShadowsUniforms contactUniforms{};
    const bool runContactShadows = enableContactShadows && contactShadowsRenderer != nullptr &&
                                   contactShadowsRenderer->prepareForComputeDispatch(
                                       cameraFrameUniforms, surfaceUniforms, true, true, contactUniforms);
    const bool runTileReset = visibilityBufferRenderer->canClassifyDeferredShadingTiles();

    if (runContactShadows && runTileReset) {
        const SDL_GPUStorageTextureReadWriteBinding contactTextureBinding{
            contactShadowsRenderer->outputTexture(), 0U, 0U, false, 0U, 0U, 0U};
        const SDL_GPUStorageBufferReadWriteBinding resetIndirectBinding{
            visibilityBufferRenderer->resources().deferredTileIndirectDrawBuffer, false, 0U, 0U, 0U};
        SDL_GPUComputePass* mergedPass =
            SDL_BeginGPUComputePass(commandBuffer, &contactTextureBinding, 1U, &resetIndirectBinding, 1U);
        if (mergedPass == nullptr) {
            return false;
        }
        contactShadowsRenderer->dispatchIntoComputePass(
            commandBuffer, mergedPass, visibilityBufferRenderer->visibilityDepthBuffer(),
            visibilityBufferRenderer->resources().resolvedSurfaceBuffer, cameraFrameUniforms, contactUniforms);
        visibilityBufferRenderer->dispatchResetDeferredTileClassificationIntoComputePass(mergedPass);
        SDL_EndGPUComputePass(mergedPass);
        contactShadowsActiveOut = true;
        deferredTileResetCompletedOut = true;
        return true;
    }

    if (runContactShadows) {
        if (!contactShadowsRenderer->recordPassWithUniforms(
                commandBuffer, visibilityBufferRenderer->visibilityDepthBuffer(),
                visibilityBufferRenderer->resources().resolvedSurfaceBuffer, cameraFrameUniforms, contactUniforms)) {
            return false;
        }
        contactShadowsActiveOut = true;
    }
    if (runTileReset) {
        const SDL_GPUStorageBufferReadWriteBinding resetIndirectBinding{
            visibilityBufferRenderer->resources().deferredTileIndirectDrawBuffer, false, 0U, 0U, 0U};
        SDL_GPUComputePass* resetPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &resetIndirectBinding, 1U);
        if (resetPass == nullptr) {
            return false;
        }
        visibilityBufferRenderer->dispatchResetDeferredTileClassificationIntoComputePass(resetPass);
        SDL_EndGPUComputePass(resetPass);
        deferredTileResetCompletedOut = true;
    }
    return true;
}

// Dispatches VisibilityBitmaskOcclusionFilter (RW texture slot 0) and ClassifyDeferredShadingTiles (RW buffer slots
// 0..1) inside a single barrier-free SDL_GPUComputePass (disjoint RW texture vs RW buffer binding tables).
[[nodiscard]] inline bool recordMergedOcclusionFilterAndTileClassifyWave(
    SDL_GPUCommandBuffer* commandBuffer, visibilityBuffer::VisibilityBufferRenderer* visibilityBufferRenderer,
    visibilityBitmaskOcclusion::VisibilityBitmaskOcclusionRenderer* occlusionRenderer,
    const virtualTerrainTexturing::VirtualTerrainTexturingRenderer* virtualTerrainTexturingRenderer,
    const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms,
    const PlanetSurfaceUniforms& surfaceUniforms,
    const visibilityBuffer::VariableRateShadingClassificationInputs& variableRateInputs, bool occlusionFilterPending,
    bool tileResetAlreadyCompleted) noexcept {
    if (commandBuffer == nullptr || visibilityBufferRenderer == nullptr) {
        return true;
    }
    const bool canMergeTileClassify =
        tileResetAlreadyCompleted && visibilityBufferRenderer->canClassifyDeferredShadingTiles();

    if (occlusionFilterPending && occlusionRenderer != nullptr && canMergeTileClassify) {
        const SDL_GPUStorageTextureReadWriteBinding filteredTextureBinding{
            occlusionRenderer->outputTexture(), 0U, 0U, false, 0U, 0U, 0U};
        const std::array<SDL_GPUStorageBufferReadWriteBinding, 2U> classifyBufferBindings{{
            {visibilityBufferRenderer->resources().deferredTileIndirectDrawBuffer, false, 0U, 0U, 0U},
            {visibilityBufferRenderer->resources().deferredClassifiedTileRecordsBuffer, false, 0U, 0U, 0U},
        }};
        SDL_GPUComputePass* mergedPass =
            SDL_BeginGPUComputePass(commandBuffer, &filteredTextureBinding, 1U, classifyBufferBindings.data(),
                                    static_cast<std::uint32_t>(classifyBufferBindings.size()));
        if (mergedPass == nullptr) {
            return false;
        }
        occlusionRenderer->dispatchFilterIntoComputePass(
            commandBuffer, mergedPass, visibilityBufferRenderer->visibilityDepthBuffer(), cameraFrameUniforms);
        const bool classified = visibilityBufferRenderer->dispatchClassifyDeferredShadingTilesIntoComputePass(
            commandBuffer, mergedPass, cameraFrameUniforms, surfaceUniforms, virtualTerrainTexturingRenderer,
            variableRateInputs);
        SDL_EndGPUComputePass(mergedPass);
        if (!classified) {
            return false;
        }
        visibilityBufferRenderer->finishDeferredTileClassificationCopyPass(commandBuffer,
                                                                           variableRateInputs.captureTelemetryCounters);
        return true;
    }

    if (occlusionFilterPending && occlusionRenderer != nullptr &&
        !occlusionRenderer->recordFilterPass(commandBuffer, visibilityBufferRenderer->visibilityDepthBuffer(),
                                             cameraFrameUniforms)) {
        return false;
    }
    if (canMergeTileClassify) {
        const std::array<SDL_GPUStorageBufferReadWriteBinding, 2U> classifyBufferBindings{{
            {visibilityBufferRenderer->resources().deferredTileIndirectDrawBuffer, false, 0U, 0U, 0U},
            {visibilityBufferRenderer->resources().deferredClassifiedTileRecordsBuffer, false, 0U, 0U, 0U},
        }};
        SDL_GPUComputePass* classifyPass =
            SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, classifyBufferBindings.data(),
                                    static_cast<std::uint32_t>(classifyBufferBindings.size()));
        if (classifyPass == nullptr) {
            return false;
        }
        const bool classified = visibilityBufferRenderer->dispatchClassifyDeferredShadingTilesIntoComputePass(
            commandBuffer, classifyPass, cameraFrameUniforms, surfaceUniforms, virtualTerrainTexturingRenderer,
            variableRateInputs);
        SDL_EndGPUComputePass(classifyPass);
        if (!classified) {
            return false;
        }
        visibilityBufferRenderer->finishDeferredTileClassificationCopyPass(commandBuffer,
                                                                           variableRateInputs.captureTelemetryCounters);
        return true;
    }
    return visibilityBufferRenderer->recordClassifyDeferredShadingTilesPass(
        commandBuffer, cameraFrameUniforms, surfaceUniforms, virtualTerrainTexturingRenderer, variableRateInputs);
}

// Dispatches EpipolarGodRaysRaymarch (RW texture slot 0) and CullTranslucentFluidAgainstHiZ (RW buffer slots 0..2)
// inside a single barrier-free SDL_GPUComputePass overlapped behind DeferredSurfaceShadingAndSkyComposite (Wave 7),
// followed by EpipolarGodRaysInterpolate.
[[nodiscard]] inline bool recordMergedEpipolarRaymarchAndFluidCullWave(
    SDL_GPUCommandBuffer* commandBuffer, epipolarGodRays::EpipolarGodRaysRenderer* epipolarRenderer,
    const epipolarGodRays::EpipolarGodRaysPassInputs& epipolarInputs, bool epipolarComputeActive,
    gpuFluid::GpuFluidRenderer* gpuFluidRenderer, visibilityBuffer::VisibilityBufferRenderer* visibilityBufferRenderer,
    const PlanetSurfaceUniforms& surfaceUniforms, float farPlaneMeters,
    const std::optional<SDL_Rect>& activeSceneViewport, bool cullTranslucentFluid) noexcept {
    const bool runFluidCull = cullTranslucentFluid && gpuFluidRenderer != nullptr &&
                              gpuFluidRenderer->hasDrawableTranslucentFluid() && visibilityBufferRenderer != nullptr;
    const bool runEpipolar = epipolarComputeActive && epipolarRenderer != nullptr &&
                             epipolarRenderer->epipolarInitialScatteringTexture() != nullptr;

    if (runEpipolar && runFluidCull) {
        const SDL_GPUStorageTextureReadWriteBinding epipolarTextureBinding{
            epipolarRenderer->epipolarInitialScatteringTexture(), 0U, 0U, false, 0U, 0U, 0U};
        const auto fluidBufferBindings = gpuFluidRenderer->cullStorageBufferWriteBindings();
        SDL_GPUComputePass* mergedPass =
            SDL_BeginGPUComputePass(commandBuffer, &epipolarTextureBinding, 1U, fluidBufferBindings.data(),
                                    static_cast<std::uint32_t>(fluidBufferBindings.size()));
        if (mergedPass == nullptr) {
            return false;
        }
        epipolarRenderer->dispatchRaymarchIntoComputePass(mergedPass, epipolarInputs);
        gpuFluidRenderer->dispatchCullTranslucentFluidIntoComputePass(
            commandBuffer, mergedPass, surfaceUniforms, planetSurfaceCameraNearPlaneMeters, farPlaneMeters,
            visibilityBufferRenderer->hiZPyramidTexture(), visibilityBufferRenderer->hiZWidthPixels(),
            visibilityBufferRenderer->hiZHeightPixels(), visibilityBufferRenderer->hiZPyramidMipCount(),
            activeSceneViewport);
        SDL_EndGPUComputePass(mergedPass);
        return true;
    }

    if (runFluidCull && !gpuFluidRenderer->cullTranslucentFluidAgainstHiZ(
                            commandBuffer, surfaceUniforms, planetSurfaceCameraNearPlaneMeters, farPlaneMeters,
                            visibilityBufferRenderer->hiZPyramidTexture(), visibilityBufferRenderer->hiZWidthPixels(),
                            visibilityBufferRenderer->hiZHeightPixels(), visibilityBufferRenderer->hiZPyramidMipCount(),
                            activeSceneViewport)) {
        return false;
    }
    if (runEpipolar) {
        return epipolarRenderer->recordRaymarchPass(epipolarInputs);
    }
    return true;
}

} // namespace derivean::render::world
