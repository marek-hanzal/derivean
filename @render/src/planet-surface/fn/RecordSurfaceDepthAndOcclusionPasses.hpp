#pragma once

#include "cascade-shadows/constant/CascadeShadowSettings.hpp"
#include "cascade-shadows/fn/BuildCascadeShadowPlan.hpp"
#include "cascade-shadows/schema/CascadeShadowShaderUniforms.hpp"
#include "cascade-shadows/service/CascadeShadowRenderer.hpp"
#include "planet-surface/schema/PlanetSurfacePassInputs.hpp"
#include "planet-surface/schema/PlanetSurfacePreparedFrame.hpp"
#include "planet-surface/service/DynamicSurfaceVoxelRenderer.hpp"
#include "screen-space-occlusion/service/ScreenSpaceAmbientOcclusion.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "terrain-tile-manager/service/TerrainTileManager.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstdint>

namespace derivean::render::world {

// Single opaque depth draw hook shared by 4-cascade shadows and the reversed-Z camera depth prepass.
inline void recordOpaqueSurfaceDepthGeometry(SDL_GPURenderPass* depthRenderPass, SDL_GPUCommandBuffer* commandBuffer,
                                             const PlanetSurfacePassInputs& inputs,
                                             const PlanetSurfaceUniforms& passUniforms,
                                             SurfaceDepthPassMode depthPassMode) noexcept {
    if (inputs.terrainTileManager != nullptr) {
        const bool hasTerrainForPass = (depthPassMode == SurfaceDepthPassMode::ShadowCascade)
                                           ? inputs.terrainTileManager->hasShadowCastingTiles()
                                           : inputs.terrainTileManager->hasDrawableDepthSolidTiles();
        if (hasTerrainForPass) {
            inputs.terrainTileManager->drawDepthOnly(depthRenderPass, commandBuffer, passUniforms, depthPassMode);
        }
    }
    if (inputs.dynamicVoxelRenderer != nullptr && inputs.dynamicVoxelRenderer->uploadedInstanceCount() != 0U) {
        inputs.dynamicVoxelRenderer->drawDepthOnly(depthRenderPass, commandBuffer, passUniforms, depthPassMode);
    }
}

// Encodes 4-cascade directional shadow maps (4.8 km), reversed-Z camera depth prepass (reused via LOADOP_LOAD +
// COMPAREOP_EQUAL in Pass 1), and half-res compute GTAO before Pass 1.
[[nodiscard]] inline bool recordSurfaceShadowPrepassAndOcclusion(
    const PlanetSurfacePassInputs& inputs, const PlanetSurfaceUniforms& surfaceUniforms,
    std::uint32_t resolvedDepthWidthPixels, std::uint32_t resolvedDepthHeightPixels, bool hasDynamicVoxels,
    CascadeShadowShaderUniforms& cascadeShadowUniformsOut, bool& depthPrepassExecutedOut) noexcept {
    depthPrepassExecutedOut = false;
    const PlanetSurfaceDrawOptions& options = *inputs.drawOptions;
    const PlanetSurfacePreparedFrame& preparedFrame = *inputs.preparedFrame;
    const bool hasTerrainShadowCasters =
        inputs.terrainTileManager != nullptr && inputs.terrainTileManager->hasShadowCastingTiles();
    const bool hasTerrainDepthSolid =
        inputs.terrainTileManager != nullptr && inputs.terrainTileManager->hasDrawableDepthSolidTiles();
    const bool hasShadowGeometry = hasTerrainShadowCasters || hasDynamicVoxels;
    const bool hasDepthPrepassGeometry = hasTerrainDepthSolid || hasDynamicVoxels;
    const bool hasResolvedDepthExtent = resolvedDepthWidthPixels > 0U && resolvedDepthHeightPixels > 0U;
    const float farPlaneMeters = 4.0f * static_cast<float>(engine::surfaceExplorer::outerSurfaceChartExtentMeters);

    CascadeShadowFramePlan shadowPlan = buildCascadeShadowFramePlan(
        preparedFrame.explorerView, preparedFrame.cameraViewUp, preparedFrame.verticalFieldOfViewRadians,
        preparedFrame.aspectRatio, surfaceUniforms);
    if (!hasShadowGeometry) {
        shadowPlan.shadowPassActive = false;
        shadowPlan.shaderUniforms.activeAndBlendParameters.x = 0.0f;
    }

    const auto recordDepthGeometry = [&](SDL_GPURenderPass* depthPass, SDL_GPUCommandBuffer* commands,
                                         const PlanetSurfaceUniforms& passUniforms,
                                         SurfaceDepthPassMode depthPassMode) noexcept {
        recordOpaqueSurfaceDepthGeometry(depthPass, commands, inputs, passUniforms, depthPassMode);
    };

    if (inputs.cascadeShadowRenderer != nullptr &&
        !inputs.cascadeShadowRenderer->renderShadowCascades(inputs.commandBuffer, shadowPlan, surfaceUniforms,
                                                            recordDepthGeometry)) {
        return false;
    }

    if (hasDepthPrepassGeometry && inputs.cascadeShadowRenderer != nullptr) {
        if (!inputs.cascadeShadowRenderer->recordDepthPrepass(inputs.commandBuffer, inputs.depthTarget,
                                                              options.viewport, surfaceUniforms, recordDepthGeometry)) {
            return false;
        }
        depthPrepassExecutedOut = true;
    }

    if (inputs.screenSpaceOcclusion != nullptr) {
        if (depthPrepassExecutedOut && hasResolvedDepthExtent) {
            if (!inputs.screenSpaceOcclusion->computeOcclusion(
                    inputs.commandBuffer, inputs.depthTarget, resolvedDepthWidthPixels, resolvedDepthHeightPixels,
                    options.viewport, preparedFrame.verticalFieldOfViewRadians, preparedFrame.aspectRatio,
                    cascadeShadowNearPlaneMeters, farPlaneMeters)) {
                return false;
            }
        } else {
            inputs.screenSpaceOcclusion->setInactive();
        }
    }

    cascadeShadowUniformsOut = shadowPlan.shaderUniforms;
    if (inputs.screenSpaceOcclusion != nullptr) {
        cascadeShadowUniformsOut.screenOcclusionCoordinateScaleAndActive =
            inputs.screenSpaceOcclusion->samplingCoordinateScaleAndActive();
    }
    return true;
}

} // namespace derivean::render::world
