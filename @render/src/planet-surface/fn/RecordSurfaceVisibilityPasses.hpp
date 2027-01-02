#pragma once

#include "adaptive-terrain/service/AdaptiveTerrainRenderer.hpp"
#include "gpu-fluid/service/GpuFluidRenderer.hpp"
#include "planet-surface/constant/PlanetSurfaceCameraConstants.hpp"
#include "planet-surface/schema/PlanetSurfacePassInputs.hpp"
#include "planet-surface/schema/PlanetSurfacePreparedFrame.hpp"
#include "planet-surface/schema/PlanetSurfaceTransientResources.hpp"
#include "planet-surface/service/DynamicSurfaceVoxelRenderer.hpp"
#include "sparse-sdf/service/SparseSignedDistanceRenderer.hpp"
#include "surface-chart/constant/SurfaceChartResolution.hpp"
#include "visibility-buffer/fn/HierarchicalDepthPyramidHelpers.hpp"
#include "visibility-buffer/schema/VisibilityChannelBindings.hpp"
#include "visibility-buffer/schema/VisibilityFrameUniforms.hpp"
#include "visibility-buffer/service/VisibilityBufferRenderer.hpp"

#include <SDL3/SDL_gpu.h>
#include <chrono>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::render::world {

// Encodes GPU fluid culling (previous-frame Hi-Z for opaque fluid + current-frame Hi-Z for translucent fluid), unified
// Adaptive GPU Terrain + Opaque Fluid + Dynamic Voxel single-indirect-draw Reversed-Z Visibility Buffer rasterization,
// Reversed-Z Hi-Z pyramid build, and analytical per-channel compute surface resolve.
[[nodiscard]] inline bool recordSurfaceVisibilityPasses(
    const PlanetSurfacePassInputs& inputs, const PlanetSurfaceUniforms& surfaceUniforms,
    const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms, std::uint32_t resolvedDepthWidthPixels,
    std::uint32_t resolvedDepthHeightPixels, const std::optional<SDL_Rect>& activeRenderViewport, bool hasOpaqueTerrain,
    bool hasOpaqueFluid, bool hasDynamicVoxels, const PlanetSurfaceTransientHandles& transientHandles,
    bool& visibilityResolvedOut) noexcept {
    visibilityResolvedOut = false;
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
    const visibilityBuffer::VisibilityBufferTransientOverrides visibilityTransientOverrides{
        .visibilityHardwareDepthTexture = transientHandles.visibilityHardwareDepthTexture,
        .coarseVrsRadianceTexture = transientHandles.coarseVrsRadianceTexture,
        .softwareVisibilityBuffer = transientHandles.softwareVisibilityBuffer,
        .deferredTileIndirectDrawBuffer = transientHandles.deferredTileIndirectDrawBuffer,
        .deferredClassifiedTileRecordsBuffer = transientHandles.deferredClassifiedTileRecordsBuffer,
        .hierarchicalDepthScratchBufferA = transientHandles.hierarchicalDepthScratchBufferA,
        .hierarchicalDepthScratchBufferB = transientHandles.hierarchicalDepthScratchBufferB,
    };
    if (!visibilityRenderer.ensureResources(resolvedDepthWidthPixels, resolvedDepthHeightPixels,
                                            visibilityTransientOverrides)) {
        return false;
    }
    if (inputs.gpuFluidRenderer != nullptr &&
        (hasOpaqueFluid || inputs.gpuFluidRenderer->hasDrawableTranslucentFluid())) {
        const bool previousHiZValid = visibilityRenderer.hasValidPreviousHiZ(
            currentFrameIdentity, currentEyeProjectedMeters, currentCameraLookUnit, activeRenderViewport,
            resolvedDepthWidthPixels, resolvedDepthHeightPixels);
        float opaqueHiZGuardBandPixels = 6.0f;
        if (previousHiZValid) {
            const std::uint32_t activeViewportHeightPixels = (activeRenderViewport && activeRenderViewport->h > 0)
                                                                 ? static_cast<std::uint32_t>(activeRenderViewport->h)
                                                                 : resolvedDepthHeightPixels;
            float unusedEyeDisplacementMeters = 0.0f;
            opaqueHiZGuardBandPixels = visibilityBuffer::detail::computeTemporalHiZGuardBandPixels(
                currentEyeProjectedMeters, visibilityRenderer.hiZPreviousEyeProjectedMeters(), currentCameraLookUnit,
                visibilityRenderer.hiZPreviousCameraLookUnit(), activeViewportHeightPixels,
                unusedEyeDisplacementMeters);
        }
        if (!inputs.gpuFluidRenderer->cullOpaqueFluid(
                inputs.commandBuffer, surfaceUniforms, planetSurfaceCameraNearPlaneMeters, farPlaneMeters,
                previousHiZValid, visibilityRenderer.hiZPyramidTexture(), visibilityRenderer.hiZWidthPixels(),
                visibilityRenderer.hiZHeightPixels(), visibilityRenderer.hiZPyramidMipCount(),
                visibilityRenderer.hiZPreviousViewProjectionMatrix(),
                visibilityRenderer.hiZPreviousEyeProjectedMeters(), opaqueHiZGuardBandPixels,
                visibilityRenderer.hiZPreviousViewport())) {
            return false;
        }
    }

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
    if (hasDynamicVoxels && inputs.dynamicVoxelRenderer != nullptr) {
        inputs.dynamicVoxelRenderer->attachVisibilityChannelBindings(channelBindings);
    }
    if (channelBindings.activeChannelMask == 0U) {
        return true;
    }

    if (!visibilityRenderer.initializeFallbackTexturesOnce(inputs.commandBuffer)) {
        return false;
    }
    const auto visibilityStarted = std::chrono::steady_clock::now();
    bool softwareTerrainRasterActive = false;
    if (hasOpaqueTerrain && inputs.adaptiveTerrainRenderer != nullptr) {
        const PlanetSurfaceDrawOptions& drawOptions = *inputs.drawOptions;
        SDL_GPUBuffer* activeSoftwareVisibilityBuffer = visibilityRenderer.softwareVisibilityBuffer();
        if (drawOptions.enableSoftwareMeshletRasterizer && activeSoftwareVisibilityBuffer == nullptr) {
            if (!visibilityRenderer.ensureSoftwareVisibilityBuffer()) {
                return false;
            }
            activeSoftwareVisibilityBuffer = visibilityRenderer.softwareVisibilityBuffer();
        }
        if (!inputs.adaptiveTerrainRenderer->classifyAndSoftwareRasterizeVisibility(
                inputs.commandBuffer, surfaceUniforms, cameraFrameUniforms, activeSoftwareVisibilityBuffer,
                drawOptions.enableSoftwareMeshletRasterizer,
                drawOptions.softwareMeshletMaximumTriangleSpanPixelsOverride,
                drawOptions.softwareMeshletMaximumExtentPixelsOverride)) {
            return false;
        }
        softwareTerrainRasterActive = inputs.adaptiveTerrainRenderer->softwareRasterPreparedThisFrame();
    }

    SDL_GPURenderPass* visibilityPass =
        visibilityRenderer.beginVisibilityRenderPass(inputs.commandBuffer, activeRenderViewport);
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
                                                    visibilityRenderer.pipelines().dynamicVoxelVisibilityPipeline);
    }
    SDL_EndGPURenderPass(visibilityPass);

    if (!visibilityRenderer.recordSyncVisibilityDepthPass(
            inputs.commandBuffer, cameraFrameUniforms,
            softwareTerrainRasterActive ? visibilityRenderer.softwareVisibilityBuffer() : nullptr,
            softwareTerrainRasterActive ? inputs.adaptiveTerrainRenderer->activeRasterQueueIndirectCommandsBuffer()
                                        : nullptr,
            adaptiveTerrain::adaptiveTerrainRasterQueueSoftwareDispatchWordOffset)) {
        return false;
    }
    visibilityRenderer.setLastVisibilityPassEncodeMilliseconds(
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - visibilityStarted).count());

    if (!visibilityRenderer.recordBuildHiZPyramidPass(inputs.commandBuffer)) {
        return false;
    }
    visibilityRenderer.stageHiZFrameCommit(surfaceUniforms.viewProjection, currentEyeProjectedMeters,
                                           currentCameraLookUnit, currentFrameIdentity, activeRenderViewport);

    if (inputs.gpuFluidRenderer != nullptr && inputs.gpuFluidRenderer->hasDrawableTranslucentFluid()) {
        if (!inputs.gpuFluidRenderer->cullTranslucentFluidAgainstHiZ(
                inputs.commandBuffer, surfaceUniforms, planetSurfaceCameraNearPlaneMeters, farPlaneMeters,
                visibilityRenderer.hiZPyramidTexture(), visibilityRenderer.hiZWidthPixels(),
                visibilityRenderer.hiZHeightPixels(), visibilityRenderer.hiZPyramidMipCount(), activeRenderViewport)) {
            return false;
        }
    }

    if (!visibilityRenderer.recordResolveVisibilitySurfacePass(inputs.commandBuffer, cameraFrameUniforms,
                                                               surfaceUniforms, channelBindings, false)) {
        return false;
    }
    visibilityResolvedOut = true;
    return true;
}

} // namespace derivean::render::world
