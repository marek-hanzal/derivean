#pragma once

#include "adaptive-terrain/service/AdaptiveTerrainRenderer.hpp"
#include "gpu-fluid/service/GpuFluidRenderer.hpp"
#include "planet-surface/constant/PlanetSurfaceCameraConstants.hpp"
#include "planet-surface/schema/PlanetSurfacePassInputs.hpp"
#include "planet-surface/schema/PlanetSurfacePreparedFrame.hpp"
#include "planet-surface/service/DynamicSurfaceVoxelRenderer.hpp"
#include "sparse-sdf/service/SparseSignedDistanceRenderer.hpp"
#include "surface-chart/constant/SurfaceChartResolution.hpp"
#include "visibility-buffer/schema/VisibilityChannelBindings.hpp"
#include "visibility-buffer/schema/VisibilityFrameUniforms.hpp"
#include "visibility-buffer/service/VisibilityBufferRenderer.hpp"

#include <SDL3/SDL_gpu.h>
#include <chrono>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::render::world {

// Encodes GPU fluid culling, unified Adaptive GPU Terrain + Opaque Fluid + Dynamic Voxel Reversed-Z hardware
// Visibility Buffer rasterization, Reversed-Z Hi-Z pyramid build, translucent fluid Hi-Z cull, and analytical
// per-channel compute surface resolve.
[[nodiscard]] inline bool recordSurfaceVisibilityPasses(
    const PlanetSurfacePassInputs& inputs, const PlanetSurfaceUniforms& surfaceUniforms,
    const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms, std::uint32_t resolvedDepthWidthPixels,
    std::uint32_t resolvedDepthHeightPixels, bool hasOpaqueTerrain, bool hasOpaqueFluid, bool hasDynamicVoxels,
    bool& visibilityResolvedOut) noexcept {
    visibilityResolvedOut = false;
    const PlanetSurfaceDrawOptions& options = *inputs.drawOptions;
    const PlanetSurfacePreparedFrame& preparedFrame = *inputs.preparedFrame;
    const bool hasOpaqueGeometry = hasOpaqueTerrain || hasOpaqueFluid || hasDynamicVoxels;
    const bool hasResolvedDepthExtent = resolvedDepthWidthPixels > 0U && resolvedDepthHeightPixels > 0U;
    if (!hasOpaqueGeometry || !hasResolvedDepthExtent || inputs.visibilityBufferRenderer == nullptr) {
        return true;
    }

    const float farPlaneMeters = 4.0f * static_cast<float>(engine::surfaceExplorer::outerSurfaceChartExtentMeters);
    const glm::vec3 currentEyeProjectedMeters{surfaceUniforms.eyeMetersAndRadius};
    const glm::vec3 currentCameraLookUnit{preparedFrame.explorerView.look};
    const SurfaceFrameIdentity currentFrameIdentity = inputs.sparseSignedDistanceRenderer != nullptr
                                                          ? inputs.sparseSignedDistanceRenderer->activeFrameIdentity()
                                                          : SurfaceFrameIdentity{};

    visibilityBuffer::VisibilityBufferRenderer& visibilityRenderer = *inputs.visibilityBufferRenderer;
    if (!visibilityRenderer.ensureResources(resolvedDepthWidthPixels, resolvedDepthHeightPixels)) {
        return false;
    }
    if (inputs.gpuFluidRenderer != nullptr &&
        (hasOpaqueFluid || inputs.gpuFluidRenderer->hasDrawableTranslucentFluid())) {
        if (!inputs.gpuFluidRenderer->cullOpaqueFluid(inputs.commandBuffer, surfaceUniforms,
                                                      planetSurfaceCameraNearPlaneMeters, farPlaneMeters)) {
            return false;
        }
    }

    auto& drawRecords = visibilityRenderer.scratchDrawRecords();
    drawRecords.clear();
    visibilityBuffer::VisibilityChannelBindings channelBindings{};
    channelBindings.liveMesoTilePoolBindings = inputs.liveMesoTilePoolBindings;

    if (hasOpaqueTerrain && inputs.adaptiveTerrainRenderer != nullptr &&
        inputs.sparseSignedDistanceRenderer != nullptr) {
        inputs.adaptiveTerrainRenderer->attachVisibilityChannelBindings(
            channelBindings, inputs.sparseSignedDistanceRenderer->columnContextClipmapBuffer(),
            inputs.sparseSignedDistanceRenderer->stackRecipesBuffer(),
            inputs.sparseSignedDistanceRenderer->stratigraphyRecordsBuffer(),
            inputs.sparseSignedDistanceRenderer->activeGridUniforms());
    }
    if (hasOpaqueFluid && inputs.gpuFluidRenderer != nullptr && inputs.adaptiveTerrainRenderer != nullptr &&
        inputs.adaptiveTerrainRenderer->staticPatchIndexBuffer() != nullptr) {
        inputs.gpuFluidRenderer->attachOpaqueVisibilityChannelBindings(
            channelBindings, inputs.adaptiveTerrainRenderer->staticPatchIndexBuffer());
    }
    std::uint32_t dynamicVoxelFirstDrawIdentifier = 0U;
    if (hasDynamicVoxels && inputs.dynamicVoxelRenderer != nullptr) {
        dynamicVoxelFirstDrawIdentifier =
            inputs.dynamicVoxelRenderer->collectVisibilityDraws(drawRecords, channelBindings);
    }
    if (channelBindings.activeChannelMask == 0U) {
        return true;
    }

    if (!visibilityRenderer.uploadDrawRecords(inputs.commandBuffer, drawRecords)) {
        return false;
    }
    const auto visibilityStarted = std::chrono::steady_clock::now();
    SDL_GPURenderPass* visibilityPass =
        visibilityRenderer.beginVisibilityRenderPass(inputs.commandBuffer, options.viewport);
    if (visibilityPass == nullptr) {
        return false;
    }
    if (hasOpaqueTerrain && inputs.adaptiveTerrainRenderer != nullptr) {
        inputs.adaptiveTerrainRenderer->drawVisibility(visibilityPass, inputs.commandBuffer, surfaceUniforms);
        if (hasOpaqueFluid && inputs.gpuFluidRenderer != nullptr &&
            inputs.adaptiveTerrainRenderer->staticPatchIndexBuffer() != nullptr) {
            inputs.gpuFluidRenderer->drawOpaqueVisibility(visibilityPass, inputs.commandBuffer, surfaceUniforms,
                                                          inputs.adaptiveTerrainRenderer->staticPatchIndexBuffer());
        }
    }
    if (hasDynamicVoxels && inputs.dynamicVoxelRenderer != nullptr) {
        inputs.dynamicVoxelRenderer->drawVisibility(visibilityPass, inputs.commandBuffer, surfaceUniforms,
                                                    visibilityRenderer.pipelines().dynamicVoxelVisibilityPipeline,
                                                    dynamicVoxelFirstDrawIdentifier);
    }
    SDL_EndGPURenderPass(visibilityPass);

    if (!visibilityRenderer.recordSyncVisibilityDepthPass(inputs.commandBuffer, cameraFrameUniforms)) {
        return false;
    }
    visibilityRenderer.setLastVisibilityPassEncodeMilliseconds(
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - visibilityStarted).count());

    if (!visibilityRenderer.recordBuildHiZPyramidPass(inputs.commandBuffer)) {
        return false;
    }
    visibilityRenderer.stageHiZFrameCommit(surfaceUniforms.viewProjection, currentEyeProjectedMeters,
                                           currentCameraLookUnit, currentFrameIdentity, options.viewport);

    if (inputs.gpuFluidRenderer != nullptr && inputs.gpuFluidRenderer->hasDrawableTranslucentFluid()) {
        if (!inputs.gpuFluidRenderer->cullTranslucentFluidAgainstHiZ(
                inputs.commandBuffer, surfaceUniforms, planetSurfaceCameraNearPlaneMeters, farPlaneMeters,
                visibilityRenderer.hiZPyramidTexture(), visibilityRenderer.hiZWidthPixels(),
                visibilityRenderer.hiZHeightPixels(), visibilityRenderer.hiZPyramidMipCount(), options.viewport)) {
            return false;
        }
    }

    if (!visibilityRenderer.recordResolveVisibilitySurfacePass(inputs.commandBuffer, cameraFrameUniforms,
                                                               surfaceUniforms, channelBindings)) {
        return false;
    }
    visibilityResolvedOut = true;
    return true;
}

} // namespace derivean::render::world
