// Cohesive surface visibility pass recorder (288 lines): orchestrates opaque fluid culling, terrain HW/SW visibility
// rasterization, async overlap hooks (SW raster + Horizon Panorama), depth sync, VSM compute prep, Hi-Z, and resolve.
#pragma once

#include "adaptive-terrain/service/AdaptiveTerrainRenderer.hpp"
#include "gpu-fluid/service/GpuFluidRenderer.hpp"
#include "horizon-panorama/service/HorizonPanoramaRenderer.hpp"
#include "planet-surface/constant/PlanetSurfaceCameraConstants.hpp"
#include "planet-surface/schema/AtmosphereLookupUniforms.hpp"
#include "planet-surface/schema/PlanetSurfacePassInputs.hpp"
#include "planet-surface/schema/PlanetSurfacePreparedFrame.hpp"
#include "planet-surface/schema/PlanetSurfaceTransientResources.hpp"
#include "planet-surface/service/AtmosphereLookupTextures.hpp"
#include "planet-surface/service/DynamicSurfaceVoxelRenderer.hpp"
#include "sparse-sdf/service/SparseSignedDistanceRenderer.hpp"
#include "surface-chart/constant/SurfaceChartResolution.hpp"
#include "virtual-shadow-maps/service/VirtualShadowMapRenderer.hpp"
#include "visibility-buffer/fn/HierarchicalDepthPyramidHelpers.hpp"
#include "visibility-buffer/schema/VisibilityChannelBindings.hpp"
#include "visibility-buffer/schema/VisibilityFrameUniforms.hpp"
#include "visibility-buffer/service/VisibilityBufferRenderer.hpp"

#include <SDL3/SDL_gpu.h>
#include <chrono>
#include <cstdint>
#include <glm/vec3.hpp>
#include <optional>

namespace derivean::render::world {

// Optional callbacks/hooks used when recording Visibility passes in Async Compute Overlap mode:
//   - Overlaps SoftwareRasterizeVisibility, BakeAerialPerspectiveFroxels, and HorizonPanoramaSlices directly behind
//     the Hardware VisibilityRaster render pass (Wave 1).
//   - Launches VirtualShadowMaps compute preparation (Wave 3) alongside ResolveVisibilitySurface and BuildHiZPyramid.
//   - Defers CullTranslucentFluidAgainstHiZ out of Wave 3 so it merges with EpipolarGodRaysRaymarch in Wave 7.
struct SurfaceVisibilityOverlapHooks {
    bool asyncComputeOverlapEnabled = false;
    bool recordAerialFroxelsAfterVisibilityRaster = false;
    bool recordHorizonPanoramaAfterVisibilityRaster = false;
    bool recordVirtualShadowComputeInPostVisibilityWave = false;
    bool deferTranslucentFluidHiZCull = false;
    bool hasAnyTerrainGeometry = false;
    const PlanetSurfaceUniforms* unjitteredSurfaceUniforms = nullptr;
    const AtmosphereLookupSamplingUniforms* sharedAtmosphereLookupUniforms = nullptr;
};

// Encodes GPU fluid culling, unified Adaptive GPU Terrain + Opaque Fluid + Dynamic Voxel visibility rasterization,
// Reversed-Z Hi-Z pyramid build, and analytical per-channel compute surface resolve in either serial baseline order
// or Async Compute Overlap wave order.
[[nodiscard]] inline bool recordSurfaceVisibilityPasses(
    const PlanetSurfacePassInputs& inputs, const PlanetSurfaceUniforms& surfaceUniforms,
    const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms, std::uint32_t resolvedDepthWidthPixels,
    std::uint32_t resolvedDepthHeightPixels, const std::optional<SDL_Rect>& activeRenderViewport, bool hasOpaqueTerrain,
    bool hasOpaqueFluid, bool hasDynamicVoxels, const PlanetSurfaceTransientHandles& transientHandles,
    bool& visibilityResolvedOut, const SurfaceVisibilityOverlapHooks& overlapHooks = {}) noexcept {
    visibilityResolvedOut = false;
    const PlanetSurfacePreparedFrame& preparedFrame = *inputs.preparedFrame;
    const PlanetSurfaceDrawOptions& drawOptions = *inputs.drawOptions;
    const bool hasOpaqueGeometry = hasOpaqueTerrain || hasOpaqueFluid || hasDynamicVoxels;
    const bool hasResolvedDepthExtent = resolvedDepthWidthPixels > 0U && resolvedDepthHeightPixels > 0U;
    const float farPlaneMeters = 4.0f * static_cast<float>(engine::surfaceExplorer::outerSurfaceChartExtentMeters);
    if (!hasOpaqueGeometry || !hasResolvedDepthExtent || inputs.visibilityBufferRenderer == nullptr) {
        if (inputs.gpuFluidRenderer != nullptr && inputs.gpuFluidRenderer->hasDrawableTranslucentFluid()) {
            if (!inputs.gpuFluidRenderer->cullTranslucentFluidAgainstHiZ(
                    inputs.commandBuffer, surfaceUniforms, planetSurfaceCameraNearPlaneMeters, farPlaneMeters, nullptr,
                    0U, 0U, 0U, activeRenderViewport)) {
                return false;
            }
        }
        return true;
    }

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
    SDL_GPUBuffer* activeSoftwareVisibilityBuffer = nullptr;
    if (hasOpaqueTerrain && inputs.adaptiveTerrainRenderer != nullptr) {
        activeSoftwareVisibilityBuffer = visibilityRenderer.softwareVisibilityBuffer();
        if (drawOptions.enableSoftwareMeshletRasterizer && activeSoftwareVisibilityBuffer == nullptr) {
            if (!visibilityRenderer.ensureSoftwareVisibilityBuffer()) {
                return false;
            }
            activeSoftwareVisibilityBuffer = visibilityRenderer.softwareVisibilityBuffer();
        }
        const bool runSoftwareRaster =
            drawOptions.enableSoftwareMeshletRasterizer && activeSoftwareVisibilityBuffer != nullptr;
        if (overlapHooks.asyncComputeOverlapEnabled) {
            if (!inputs.adaptiveTerrainRenderer->classifyVisibilityRasterQueues(
                    inputs.commandBuffer, surfaceUniforms, cameraFrameUniforms, runSoftwareRaster,
                    drawOptions.softwareMeshletMaximumTriangleSpanPixelsOverride,
                    drawOptions.softwareMeshletMaximumExtentPixelsOverride)) {
                return false;
            }
        } else {
            if (!inputs.adaptiveTerrainRenderer->classifyAndSoftwareRasterizeVisibility(
                    inputs.commandBuffer, surfaceUniforms, cameraFrameUniforms, activeSoftwareVisibilityBuffer,
                    drawOptions.enableSoftwareMeshletRasterizer,
                    drawOptions.softwareMeshletMaximumTriangleSpanPixelsOverride,
                    drawOptions.softwareMeshletMaximumExtentPixelsOverride)) {
                return false;
            }
            softwareTerrainRasterActive = inputs.adaptiveTerrainRenderer->softwareRasterPreparedThisFrame();
        }
    }

    // Wave 1 (Graphics): Hardware Visibility Buffer rasterization.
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

    // Wave 1 (AsyncCompute overlapped directly behind Hardware VisibilityRaster with zero resource hazards):
    // SoftwareRasterizeVisibility + BakeAerialPerspectiveFroxels + HorizonPanoramaSlices.
    if (overlapHooks.asyncComputeOverlapEnabled) {
        if (hasOpaqueTerrain && inputs.adaptiveTerrainRenderer != nullptr &&
            drawOptions.enableSoftwareMeshletRasterizer && activeSoftwareVisibilityBuffer != nullptr) {
            if (!inputs.adaptiveTerrainRenderer->recordSoftwareRasterizeVisibility(
                    inputs.commandBuffer, surfaceUniforms, cameraFrameUniforms, activeSoftwareVisibilityBuffer)) {
                return false;
            }
            softwareTerrainRasterActive = inputs.adaptiveTerrainRenderer->softwareRasterPreparedThisFrame();
        }
        if (overlapHooks.recordAerialFroxelsAfterVisibilityRaster && inputs.atmosphereLookupTextures != nullptr &&
            !inputs.atmosphereLookupTextures->recordAerialPerspectiveFroxelPass(inputs.commandBuffer, preparedFrame,
                                                                                *inputs.volumetricCloudNoise,
                                                                                overlapHooks.hasAnyTerrainGeometry)) {
            return false;
        }
        if (overlapHooks.recordHorizonPanoramaAfterVisibilityRaster && inputs.horizonPanoramaRenderer != nullptr &&
            inputs.sparseSignedDistanceRenderer != nullptr &&
            inputs.sparseSignedDistanceRenderer->hasValidColumnContextClipmap() &&
            overlapHooks.unjitteredSurfaceUniforms != nullptr &&
            overlapHooks.sharedAtmosphereLookupUniforms != nullptr) {
            const auto& sparseSdf = *inputs.sparseSignedDistanceRenderer;
            const std::uint32_t horizonDirtyRingMask = sparseSdf.lastDirtyClipmapRingMask() |
                                                       sparseSdf.lastMutatedSolidClipmapRingMask() |
                                                       sparseSdf.lastDirtyFluidClipmapRingMask();
            SDL_GPUTexture* directTransmittance = inputs.atmosphereLookupTextures != nullptr
                                                      ? inputs.atmosphereLookupTextures->directTransmittanceTexture()
                                                      : nullptr;
            if (!inputs.horizonPanoramaRenderer->prepareAndUpdateSlices(
                    inputs.commandBuffer, *overlapHooks.unjitteredSurfaceUniforms, sparseSdf.activeGridUniforms(),
                    sparseSdf.columnContextClipmapBuffer(), directTransmittance,
                    *overlapHooks.sharedAtmosphereLookupUniforms, sparseSdf.activeFrameIdentity(), horizonDirtyRingMask,
                    drawOptions.allowProgressiveChunkStreaming, inputs.volumetricCloudNoise,
                    inputs.terrainBounceRadianceMap)) {
                return false;
            }
        }
    }

    // Wave 2: Merge Hardware + Software Visibility depth and payload.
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

    // Wave 3 (AsyncCompute): VSM Prepare/Mark/Allocate/Cull + ResolveVisibilitySurface + BuildHiZPyramid.
    if (overlapHooks.asyncComputeOverlapEnabled && overlapHooks.recordVirtualShadowComputeInPostVisibilityWave &&
        inputs.virtualShadowMapRenderer != nullptr && hasOpaqueTerrain && inputs.adaptiveTerrainRenderer != nullptr &&
        overlapHooks.unjitteredSurfaceUniforms != nullptr) {
        if (!inputs.virtualShadowMapRenderer->prepareAndRecordComputePasses(
                inputs.commandBuffer, cameraFrameUniforms, *overlapHooks.unjitteredSurfaceUniforms,
                currentFrameIdentity, inputs.relief, visibilityRenderer.visibilityDepthBuffer(),
                *inputs.adaptiveTerrainRenderer, drawOptions.allowProgressiveChunkStreaming,
                transientHandles.virtualShadowDirtyPageWorkListBuffer,
                transientHandles.virtualShadowPatchPageDrawPairsBuffer)) {
            return false;
        }
    }

    if (!visibilityRenderer.recordBuildHiZPyramidPass(inputs.commandBuffer)) {
        return false;
    }
    visibilityRenderer.stageHiZFrameCommit(surfaceUniforms.viewProjection, currentEyeProjectedMeters,
                                           currentCameraLookUnit, currentFrameIdentity, activeRenderViewport);

    if (!overlapHooks.deferTranslucentFluidHiZCull && inputs.gpuFluidRenderer != nullptr &&
        inputs.gpuFluidRenderer->hasDrawableTranslucentFluid()) {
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
