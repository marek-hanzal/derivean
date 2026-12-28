#pragma once

#include "cascade-shadows/constant/CascadeShadowSettings.hpp"
#include "cascade-shadows/fn/BuildCascadeShadowPlan.hpp"
#include "cascade-shadows/schema/CascadeShadowShaderUniforms.hpp"
#include "cascade-shadows/service/CascadeShadowRenderer.hpp"
#include "planet-surface/fn/SurfaceGeometryBufferOperations.hpp"
#include "planet-surface/schema/PlanetSurfacePassInputs.hpp"
#include "planet-surface/schema/PlanetSurfacePreparedFrame.hpp"
#include "planet-surface/service/DynamicSurfaceVoxelRenderer.hpp"
#include "screen-space-occlusion/service/ScreenSpaceAmbientOcclusion.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-volumetric-terrain/service/VolumetricTerrainRenderer.hpp"
#include "three-band-terrain/service/BreaklineMeshletRenderer.hpp"
#include "three-band-terrain/service/HorizonEnvelopeRenderer.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstdint>

namespace derivean::render::world {

// Single opaque depth draw hook shared by 3-cascade shadows and the reversed-Z camera depth prepass.
// Slice 3 VolumetricTerrainRenderer plugs directly here (2 lines) to cast shadows and populate GTAO depth.
inline void recordOpaqueSurfaceDepthGeometry(SDL_GPURenderPass* depthRenderPass, SDL_GPUCommandBuffer* commandBuffer,
                                             const PlanetSurfacePassInputs& inputs,
                                             const PlanetSurfaceUniforms& passUniforms,
                                             SurfaceDepthPassMode depthPassMode, bool hasSurfaceGeometry) noexcept {
    if (hasSurfaceGeometry && inputs.cascadeShadowRenderer != nullptr) {
        if (SDL_GPUGraphicsPipeline* surfaceDepthPipeline =
                inputs.cascadeShadowRenderer->surfaceDepthPipeline(depthPassMode);
            surfaceDepthPipeline != nullptr) {
            SDL_BindGPUGraphicsPipeline(depthRenderPass, surfaceDepthPipeline);
            const SDL_GPUBufferBinding indexBinding{inputs.indexBuffer, 0U};
            SDL_BindGPUIndexBuffer(depthRenderPass, &indexBinding, SDL_GPU_INDEXELEMENTSIZE_16BIT);
            drawSurfaceGeometryGpuBuffer(depthRenderPass, commandBuffer, passUniforms, *inputs.staticGeometryBuffer,
                                         false);
            drawSurfaceGeometryGpuBuffer(depthRenderPass, commandBuffer, passUniforms, *inputs.dynamicGeometryBuffer,
                                         false);
        }
    }
    if (inputs.volumetricTerrainRenderer != nullptr) {
        const bool hasVolumetricForPass = (depthPassMode == SurfaceDepthPassMode::ShadowCascade)
                                              ? inputs.volumetricTerrainRenderer->hasShadowCastingBricks()
                                              : inputs.volumetricTerrainRenderer->hasDrawableBricks();
        if (hasVolumetricForPass) {
            inputs.volumetricTerrainRenderer->drawDepthOnly(depthRenderPass, commandBuffer, passUniforms,
                                                            depthPassMode);
        }
    }
    if (inputs.breaklineMeshletRenderer != nullptr && inputs.breaklineMeshletRenderer->hasDrawableMeshlets()) {
        inputs.breaklineMeshletRenderer->drawDepthOnly(depthRenderPass, commandBuffer, passUniforms, depthPassMode);
    }
    if (depthPassMode == SurfaceDepthPassMode::CameraDepthPrepass && inputs.horizonEnvelopeRenderer != nullptr &&
        inputs.horizonEnvelopeRenderer->hasDrawableRing()) {
        inputs.horizonEnvelopeRenderer->drawDepthPrepass(depthRenderPass, commandBuffer, passUniforms);
    }
    if (inputs.dynamicVoxelRenderer != nullptr && inputs.dynamicVoxelRenderer->uploadedInstanceCount() != 0U) {
        inputs.dynamicVoxelRenderer->drawDepthOnly(depthRenderPass, commandBuffer, passUniforms, depthPassMode);
    }
}

// Encodes 3-cascade directional shadow maps, reversed-Z camera depth prepass, and half-res compute GTAO before Pass 1.
[[nodiscard]] inline bool recordSurfaceShadowPrepassAndOcclusion(
    const PlanetSurfacePassInputs& inputs, const PlanetSurfaceUniforms& surfaceUniforms,
    std::uint32_t resolvedDepthWidthPixels, std::uint32_t resolvedDepthHeightPixels, bool hasSurfaceGeometry,
    bool hasVolumetricTerrain, bool hasDynamicVoxels, CascadeShadowShaderUniforms& cascadeShadowUniformsOut) noexcept {
    bool depthPrepassExecuted = false;
    const PlanetSurfaceDrawOptions& options = *inputs.drawOptions;
    const PlanetSurfacePreparedFrame& preparedFrame = *inputs.preparedFrame;
    const bool hasVolumetricShadowCasters =
        inputs.volumetricTerrainRenderer != nullptr && inputs.volumetricTerrainRenderer->hasShadowCastingBricks();
    const bool hasBreaklineMeshlets =
        inputs.breaklineMeshletRenderer != nullptr && inputs.breaklineMeshletRenderer->hasDrawableMeshlets();
    const bool hasHorizonEnvelope =
        inputs.horizonEnvelopeRenderer != nullptr && inputs.horizonEnvelopeRenderer->hasDrawableRing();
    const bool hasOpaqueDepthGeometry = hasSurfaceGeometry || hasVolumetricTerrain || hasVolumetricShadowCasters ||
                                        hasBreaklineMeshlets || hasHorizonEnvelope || hasDynamicVoxels;
    const bool hasResolvedDepthExtent = resolvedDepthWidthPixels > 0U && resolvedDepthHeightPixels > 0U;
    const float farPlaneMeters = 4.0f * static_cast<float>(engine::surfaceExplorer::outerSurfaceChartExtentMeters);

    CascadeShadowFramePlan shadowPlan = buildCascadeShadowFramePlan(
        preparedFrame.explorerView, preparedFrame.cameraViewUp, preparedFrame.verticalFieldOfViewRadians,
        preparedFrame.aspectRatio, surfaceUniforms);
    if (!hasOpaqueDepthGeometry) {
        shadowPlan.shadowPassActive = false;
        shadowPlan.shaderUniforms.activeAndBlendParameters.x = 0.0f;
    }

    const auto recordDepthGeometry = [&](SDL_GPURenderPass* depthPass, SDL_GPUCommandBuffer* commands,
                                         const PlanetSurfaceUniforms& passUniforms,
                                         SurfaceDepthPassMode depthPassMode) noexcept {
        recordOpaqueSurfaceDepthGeometry(depthPass, commands, inputs, passUniforms, depthPassMode, hasSurfaceGeometry);
    };

    if (inputs.cascadeShadowRenderer != nullptr &&
        !inputs.cascadeShadowRenderer->renderShadowCascades(inputs.commandBuffer, shadowPlan, surfaceUniforms,
                                                            recordDepthGeometry)) {
        return false;
    }

    if (hasOpaqueDepthGeometry && inputs.cascadeShadowRenderer != nullptr) {
        if (!inputs.cascadeShadowRenderer->recordDepthPrepass(inputs.commandBuffer, inputs.depthTarget,
                                                              options.viewport, surfaceUniforms, recordDepthGeometry)) {
            return false;
        }
        depthPrepassExecuted = true;
    }

    if (inputs.screenSpaceOcclusion != nullptr) {
        if (depthPrepassExecuted && hasResolvedDepthExtent) {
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
