#pragma once

#include "cascade-shadows/constant/CascadeShadowSettings.hpp"
#include "cascade-shadows/fn/BuildCascadeShadowPlan.hpp"
#include "cascade-shadows/schema/CascadeShadowShaderUniforms.hpp"
#include "cascade-shadows/service/CascadeShadowRenderer.hpp"
#include "planet-surface/schema/PlanetSurfacePassInputs.hpp"
#include "planet-surface/schema/PlanetSurfacePreparedFrame.hpp"
#include "planet-surface/service/DynamicSurfaceVoxelRenderer.hpp"
#include "screen-space-occlusion/service/ScreenSpaceAmbientOcclusion.hpp"
#include "sparse-sdf/service/SparseSignedDistanceRenderer.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "terrain-tile-manager/service/TerrainTileManager.hpp"
#include "visibility-buffer/schema/VisibilityChannelBindings.hpp"
#include "visibility-buffer/schema/VisibilityFrameUniforms.hpp"
#include "visibility-buffer/service/VisibilityBufferRenderer.hpp"

#include <SDL3/SDL_gpu.h>
#include <chrono>
#include <cstdint>

namespace derivean::render::world {

// Single opaque depth draw hook used by 4-cascade directional shadow maps.
inline void recordOpaqueSurfaceShadowGeometry(SDL_GPURenderPass* depthRenderPass, SDL_GPUCommandBuffer* commandBuffer,
                                              const PlanetSurfacePassInputs& inputs,
                                              const PlanetSurfaceUniforms& passUniforms,
                                              SurfaceDepthPassMode depthPassMode) noexcept {
    if (inputs.terrainTileManager != nullptr && inputs.terrainTileManager->hasShadowCastingTiles()) {
        inputs.terrainTileManager->drawDepthOnly(depthRenderPass, commandBuffer, passUniforms, depthPassMode);
    }
    if (inputs.dynamicVoxelRenderer != nullptr && inputs.dynamicVoxelRenderer->uploadedInstanceCount() != 0U) {
        inputs.dynamicVoxelRenderer->drawDepthOnly(depthRenderPass, commandBuffer, passUniforms, depthPassMode);
    }
}

// Encodes 4-cascade directional shadow maps (4.8 km), single-pass hardware Visibility Buffer rasterization (Pass A),
// unified depth buffer synchronization (Pass B — merge point for Phase 2 SDF & Phase 3 Surfels), half-resolution
// compute GTAO reading visibilityDepthBuffer directly (Pass C), and per-active-channel analytical surface resolve
// (Pass D) prior to the Single Fullscreen Deferred Shading Pass (Pass E).
[[nodiscard]] inline bool recordSurfaceShadowVisibilityAndOcclusion(
    const PlanetSurfacePassInputs& inputs, const PlanetSurfaceUniforms& surfaceUniforms,
    const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms, std::uint32_t resolvedDepthWidthPixels,
    std::uint32_t resolvedDepthHeightPixels, bool hasOpaqueTerrain, bool hasDynamicVoxels,
    CascadeShadowShaderUniforms& cascadeShadowUniformsOut, bool& visibilityResolvedOut) noexcept {
    visibilityResolvedOut = false;
    const PlanetSurfaceDrawOptions& options = *inputs.drawOptions;
    const PlanetSurfacePreparedFrame& preparedFrame = *inputs.preparedFrame;
    const bool hasTerrainShadowCasters =
        inputs.terrainTileManager != nullptr && inputs.terrainTileManager->hasShadowCastingTiles();
    const bool hasShadowGeometry = hasTerrainShadowCasters || hasDynamicVoxels;
    const bool hasSparseSdfBandA = inputs.sparseSignedDistanceRenderer != nullptr &&
                                   inputs.sparseSignedDistanceRenderer->isActiveForCurrentFrame();
    const bool hasOpaqueGeometry = hasOpaqueTerrain || hasDynamicVoxels || hasSparseSdfBandA;
    const bool hasResolvedDepthExtent = resolvedDepthWidthPixels > 0U && resolvedDepthHeightPixels > 0U;
    const float farPlaneMeters = 4.0f * static_cast<float>(engine::surfaceExplorer::outerSurfaceChartExtentMeters);

    CascadeShadowFramePlan shadowPlan = buildCascadeShadowFramePlan(
        preparedFrame.explorerView, preparedFrame.cameraViewUp, preparedFrame.verticalFieldOfViewRadians,
        preparedFrame.aspectRatio, surfaceUniforms);
    if (!hasShadowGeometry) {
        shadowPlan.shadowPassActive = false;
        shadowPlan.shaderUniforms.activeAndBlendParameters.x = 0.0f;
    }

    const auto recordShadowGeometry = [&](SDL_GPURenderPass* depthPass, SDL_GPUCommandBuffer* commands,
                                          const PlanetSurfaceUniforms& passUniforms,
                                          SurfaceDepthPassMode depthPassMode) noexcept {
        recordOpaqueSurfaceShadowGeometry(depthPass, commands, inputs, passUniforms, depthPassMode);
    };
    if (inputs.cascadeShadowRenderer != nullptr &&
        !inputs.cascadeShadowRenderer->renderShadowCascades(inputs.commandBuffer, shadowPlan, surfaceUniforms,
                                                            recordShadowGeometry)) {
        return false;
    }

    if (hasOpaqueGeometry && hasResolvedDepthExtent && inputs.visibilityBufferRenderer != nullptr) {
        visibilityBuffer::VisibilityBufferRenderer& visibilityRenderer = *inputs.visibilityBufferRenderer;
        if (!visibilityRenderer.ensureResources(resolvedDepthWidthPixels, resolvedDepthHeightPixels)) {
            return false;
        }
        auto& drawRecords = visibilityRenderer.scratchDrawRecords();
        drawRecords.clear();
        visibilityBuffer::VisibilityChannelBindings channelBindings{};
        terrainTileManager::TerrainTileVisibilityDrawOffsets terrainDrawOffsets{};
        if (hasOpaqueTerrain && inputs.terrainTileManager != nullptr) {
            inputs.terrainTileManager->collectVisibilityDraws(drawRecords, channelBindings, terrainDrawOffsets);
        }
        std::uint32_t dynamicVoxelFirstDrawIdentifier = 0U;
        if (hasDynamicVoxels && inputs.dynamicVoxelRenderer != nullptr) {
            dynamicVoxelFirstDrawIdentifier =
                inputs.dynamicVoxelRenderer->collectVisibilityDraws(drawRecords, channelBindings);
        }
        if ((channelBindings.activeChannelMask != 0U && !drawRecords.empty()) || hasSparseSdfBandA) {
            if (!visibilityRenderer.uploadDrawRecords(inputs.commandBuffer, drawRecords)) {
                return false;
            }
            const float bandACutoutRadiusMeters =
                hasSparseSdfBandA ? inputs.sparseSignedDistanceRenderer->activeBandACutoutRadiusMeters() : 0.0f;
            const auto visibilityStarted = std::chrono::steady_clock::now();
            SDL_GPURenderPass* visibilityPass =
                visibilityRenderer.beginVisibilityRenderPass(inputs.commandBuffer, options.viewport);
            if (visibilityPass == nullptr) {
                return false;
            }
            if (hasOpaqueTerrain && inputs.terrainTileManager != nullptr) {
                inputs.terrainTileManager->drawVisibility(visibilityPass, inputs.commandBuffer, surfaceUniforms,
                                                          visibilityRenderer.pipelines(), terrainDrawOffsets,
                                                          bandACutoutRadiusMeters);
            }
            if (hasDynamicVoxels && inputs.dynamicVoxelRenderer != nullptr) {
                inputs.dynamicVoxelRenderer->drawVisibility(
                    visibilityPass, inputs.commandBuffer, surfaceUniforms,
                    visibilityRenderer.pipelines().dynamicVoxelVisibilityPipeline, dynamicVoxelFirstDrawIdentifier);
            }
            SDL_EndGPURenderPass(visibilityPass);
            visibilityRenderer.setLastVisibilityPassEncodeMilliseconds(
                std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - visibilityStarted)
                    .count());

            if (!visibilityRenderer.recordSyncVisibilityDepthPass(inputs.commandBuffer, cameraFrameUniforms)) {
                return false;
            }
            // Phase 2 (#615) GPU Sparse 3D SDF Compute Raymarching merges directly into visibilityDepthBuffer,
            // visibilityPayloadTexture (Channel 6), and resolvedSurfaceBuffer BEFORE GTAO and channel resolve!
            if (hasSparseSdfBandA) {
                if (!inputs.sparseSignedDistanceRenderer->recordRaymarchVisibilityPass(
                        inputs.commandBuffer, visibilityRenderer.resources(), cameraFrameUniforms, surfaceUniforms)) {
                    return false;
                }
            }

            if (inputs.screenSpaceOcclusion != nullptr) {
                if (!inputs.screenSpaceOcclusion->computeOcclusionFromVisibilityDepth(
                        inputs.commandBuffer, visibilityRenderer.visibilityDepthBuffer(), resolvedDepthWidthPixels,
                        resolvedDepthHeightPixels, options.viewport, preparedFrame.verticalFieldOfViewRadians,
                        preparedFrame.aspectRatio, cascadeShadowNearPlaneMeters, farPlaneMeters)) {
                    return false;
                }
            }
            if (!visibilityRenderer.recordResolveVisibilitySurfacePass(
                    inputs.commandBuffer, cameraFrameUniforms, surfaceUniforms, channelBindings, hasSparseSdfBandA)) {
                return false;
            }
            visibilityResolvedOut = true;
        }
    }

    if (!visibilityResolvedOut && inputs.screenSpaceOcclusion != nullptr) {
        inputs.screenSpaceOcclusion->setInactive();
    }

    cascadeShadowUniformsOut = shadowPlan.shaderUniforms;
    if (inputs.screenSpaceOcclusion != nullptr) {
        cascadeShadowUniformsOut.screenOcclusionCoordinateScaleAndActive =
            inputs.screenSpaceOcclusion->samplingCoordinateScaleAndActive();
    }
    return true;
}

} // namespace derivean::render::world
