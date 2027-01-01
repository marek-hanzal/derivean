// Cohesive pass-recording header (353 lines): sequences 4-cascade GPU macro shadows, 2-pass Reversed-Z Hi-Z
// Visibility Buffer opaque rasterization (Band A Sparse SDF + Band A 3D Surfels + Band B/C GPU Meshlets + Opaque
// Fluid + Dynamic Voxels), analytical Visibility Buffer compute resolve, SSAO, and Band A 1-bounce SDF GI.
#pragma once

#include "adaptive-terrain/service/AdaptiveTerrainRenderer.hpp"
#include "cascade-shadows/constant/CascadeShadowSettings.hpp"
#include "cascade-shadows/fn/BuildCascadeShadowPlan.hpp"
#include "cascade-shadows/schema/CascadeShadowShaderUniforms.hpp"
#include "cascade-shadows/service/CascadeShadowRenderer.hpp"
#include "gpu-fluid/service/GpuFluidRenderer.hpp"
#include "gpu-meshlets/service/GpuTerrainMeshletRenderer.hpp"
#include "gpu-surfels/service/GpuSurfelRenderer.hpp"
#include "planet-surface/schema/PlanetSurfacePassInputs.hpp"
#include "planet-surface/schema/PlanetSurfacePreparedFrame.hpp"
#include "planet-surface/service/DynamicSurfaceVoxelRenderer.hpp"
#include "prismatic-meshlets/service/PrismaticColumnMeshletRenderer.hpp"
#include "screen-space-occlusion/service/ScreenSpaceAmbientOcclusion.hpp"
#include "sdf-global-illumination/service/SdfGlobalIlluminationRenderer.hpp"
#include "sparse-sdf/service/SparseSignedDistanceRenderer.hpp"
#include "surface-chart/constant/SurfaceChartResolution.hpp"
#include "temporal-antialiasing/schema/TemporalAntialiasingPreparedFrame.hpp"
#include "temporal-antialiasing/service/TemporalAntialiasingRenderer.hpp"
#include "visibility-buffer/schema/VisibilityChannelBindings.hpp"
#include "visibility-buffer/schema/VisibilityFrameUniforms.hpp"
#include "visibility-buffer/service/VisibilityBufferRenderer.hpp"

#include <SDL3/SDL_gpu.h>
#include <chrono>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::render::world {

// Single opaque depth draw hook used by 4-cascade directional shadow maps (GPU terrain meshlets, opaque fluid,
// and dynamic surface voxels).
inline void recordOpaqueSurfaceShadowGeometry(SDL_GPURenderPass* depthRenderPass, SDL_GPUCommandBuffer* commandBuffer,
                                              const PlanetSurfacePassInputs& inputs,
                                              const PlanetSurfaceUniforms& passUniforms,
                                              const glm::vec3& /*observerChartMeters*/,
                                              SurfaceDepthPassMode depthPassMode, std::uint32_t cascadeIndex) noexcept {
    if (inputs.adaptiveTerrainRenderer != nullptr && inputs.adaptiveTerrainRenderer->isReadyForCurrentFrame()) {
        inputs.adaptiveTerrainRenderer->drawShadowCascade(depthRenderPass, commandBuffer, passUniforms);
        if (inputs.gpuFluidRenderer != nullptr && inputs.gpuFluidRenderer->hasDrawableOpaqueFluid() &&
            inputs.adaptiveTerrainRenderer->staticPatchIndexBuffer() != nullptr) {
            inputs.gpuFluidRenderer->drawOpaqueShadowCascade(depthRenderPass, commandBuffer, passUniforms,
                                                             inputs.adaptiveTerrainRenderer->staticPatchIndexBuffer(),
                                                             cascadeIndex);
        }
    }
    if (inputs.dynamicVoxelRenderer != nullptr && inputs.dynamicVoxelRenderer->uploadedInstanceCount() != 0U) {
        inputs.dynamicVoxelRenderer->drawDepthOnly(depthRenderPass, commandBuffer, passUniforms, depthPassMode);
    }
}

// Encodes GPU meshlet + fluid frustum/Hi-Z culling, 4-cascade macro shadow maps (4.8 km), 2-pass Reversed-Z Hi-Z
// hardware Visibility Buffer rasterization (zero disocclusion popping!), Band A Sparse 3D SDF compute raymarching,
// Final shared Reversed-Z Hi-Z pyramid build, Phase 3 (#616) 3D Surfel Compute Software Rasterizer + Channel 7 resolve,
// half-resolution compute GTAO, and analytical per-channel compute surface resolve.
[[nodiscard]] inline bool recordSurfaceShadowVisibilityAndOcclusion(
    const PlanetSurfacePassInputs& inputs, const PlanetSurfaceUniforms& surfaceUniforms,
    const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms,
    const temporalAntialiasing::TemporalAntialiasingPreparedFrame& temporalFrame,
    std::uint32_t resolvedDepthWidthPixels, std::uint32_t resolvedDepthHeightPixels, bool hasOpaqueTerrain,
    bool hasOpaqueFluid, bool hasDynamicVoxels, CascadeShadowShaderUniforms& cascadeShadowUniformsOut,
    bool& visibilityResolvedOut) noexcept {
    visibilityResolvedOut = false;
    const PlanetSurfaceDrawOptions& options = *inputs.drawOptions;
    const PlanetSurfacePreparedFrame& preparedFrame = *inputs.preparedFrame;
    // Unified single-tree adaptive GPU terrain (zero rings, zero Band A/B/C cutouts).
    const bool hasShadowGeometry = hasOpaqueTerrain || hasOpaqueFluid || hasDynamicVoxels;
    const bool hasOpaqueGeometry = hasOpaqueTerrain || hasOpaqueFluid || hasDynamicVoxels;
    const bool hasResolvedDepthExtent = resolvedDepthWidthPixels > 0U && resolvedDepthHeightPixels > 0U;
    const float farPlaneMeters = 4.0f * static_cast<float>(engine::surfaceExplorer::outerSurfaceChartExtentMeters);

    CascadeShadowFramePlan shadowPlan = buildCascadeShadowFramePlan(
        preparedFrame.explorerView, preparedFrame.cameraViewUp, preparedFrame.verticalFieldOfViewRadians,
        preparedFrame.aspectRatio, surfaceUniforms);
    if (!hasShadowGeometry) {
        shadowPlan.shadowPassActive = false;
        shadowPlan.shaderUniforms.activeAndBlendParameters.x = 0.0f;
    }

    const glm::vec3 observerChartMeters =
        inputs.sparseSignedDistanceRenderer != nullptr &&
                inputs.sparseSignedDistanceRenderer->hasValidColumnContextClipmap()
            ? glm::vec3(inputs.sparseSignedDistanceRenderer->activeGridUniforms().observerChartAndElapsedSeconds)
            : glm::vec3(preparedFrame.explorerView.eyeMeters);
    const glm::vec3 currentEyeProjectedMeters{surfaceUniforms.eyeMetersAndRadius};
    const glm::vec3 currentCameraLookUnit{preparedFrame.explorerView.look};
    const SurfaceFrameIdentity currentFrameIdentity = inputs.sparseSignedDistanceRenderer != nullptr
                                                          ? inputs.sparseSignedDistanceRenderer->activeFrameIdentity()
                                                          : SurfaceFrameIdentity{};

    if (hasOpaqueGeometry && hasResolvedDepthExtent && inputs.visibilityBufferRenderer != nullptr) {
        visibilityBuffer::VisibilityBufferRenderer& visibilityRenderer = *inputs.visibilityBufferRenderer;
        if (!visibilityRenderer.ensureResources(resolvedDepthWidthPixels, resolvedDepthHeightPixels)) {
            return false;
        }
        if (inputs.gpuFluidRenderer != nullptr &&
            (hasOpaqueFluid || inputs.gpuFluidRenderer->hasDrawableTranslucentFluid())) {
            if (!inputs.gpuFluidRenderer->cullOpaqueAndShadowFluid(inputs.commandBuffer, surfaceUniforms, shadowPlan,
                                                                   cascadeShadowNearPlaneMeters, farPlaneMeters)) {
                return false;
            }
        }
    }

    const auto recordShadowGeometry = [&](SDL_GPURenderPass* depthPass, SDL_GPUCommandBuffer* commands,
                                          const PlanetSurfaceUniforms& passUniforms, SurfaceDepthPassMode depthPassMode,
                                          std::uint32_t cascadeIndex) noexcept {
        recordOpaqueSurfaceShadowGeometry(depthPass, commands, inputs, passUniforms, observerChartMeters, depthPassMode,
                                          cascadeIndex);
    };
    if (inputs.cascadeShadowRenderer != nullptr &&
        !inputs.cascadeShadowRenderer->renderShadowCascades(inputs.commandBuffer, shadowPlan, surfaceUniforms,
                                                            recordShadowGeometry)) {
        return false;
    }

    if (hasOpaqueGeometry && hasResolvedDepthExtent && inputs.visibilityBufferRenderer != nullptr) {
        visibilityBuffer::VisibilityBufferRenderer& visibilityRenderer = *inputs.visibilityBufferRenderer;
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

        if (channelBindings.activeChannelMask != 0U) {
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
                    inputs.gpuFluidRenderer->drawOpaqueVisibility(
                        visibilityPass, inputs.commandBuffer, surfaceUniforms,
                        inputs.adaptiveTerrainRenderer->staticPatchIndexBuffer());
                }
            }
            if (hasDynamicVoxels && inputs.dynamicVoxelRenderer != nullptr) {
                inputs.dynamicVoxelRenderer->drawVisibility(
                    visibilityPass, inputs.commandBuffer, surfaceUniforms,
                    visibilityRenderer.pipelines().dynamicVoxelVisibilityPipeline, dynamicVoxelFirstDrawIdentifier);
            }
            SDL_EndGPURenderPass(visibilityPass);

            if (!visibilityRenderer.recordSyncVisibilityDepthPass(inputs.commandBuffer, cameraFrameUniforms)) {
                return false;
            }
            visibilityRenderer.setLastVisibilityPassEncodeMilliseconds(
                std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - visibilityStarted)
                    .count());

            if (!visibilityRenderer.recordBuildHiZPyramidPass(inputs.commandBuffer)) {
                return false;
            }
            visibilityRenderer.stageHiZFrameCommit(surfaceUniforms.viewProjection, currentEyeProjectedMeters,
                                                   currentCameraLookUnit, currentFrameIdentity, options.viewport);

            if (inputs.gpuFluidRenderer != nullptr && inputs.gpuFluidRenderer->hasDrawableTranslucentFluid()) {
                if (!inputs.gpuFluidRenderer->cullTranslucentFluidAgainstHiZ(
                        inputs.commandBuffer, surfaceUniforms, cascadeShadowNearPlaneMeters, farPlaneMeters,
                        visibilityRenderer.hiZPyramidTexture(), visibilityRenderer.hiZWidthPixels(),
                        visibilityRenderer.hiZHeightPixels(), visibilityRenderer.hiZPyramidMipCount(),
                        options.viewport)) {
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
            if (!visibilityRenderer.recordResolveVisibilitySurfacePass(inputs.commandBuffer, cameraFrameUniforms,
                                                                       surfaceUniforms, channelBindings)) {
                return false;
            }
            visibilityResolvedOut = true;

            if (temporalFrame.active && inputs.temporalAntialiasingRenderer != nullptr) {
                if (!inputs.temporalAntialiasingRenderer->recordOpaqueMotionVectorsPass(
                        inputs.commandBuffer, temporalFrame, cameraFrameUniforms,
                        visibilityRenderer.visibilityDepthBuffer(), true)) {
                    return false;
                }
            }
            if (inputs.sdfGlobalIlluminationRenderer != nullptr) {
                inputs.sdfGlobalIlluminationRenderer->setInactive();
            }
        }
    }

    if (!visibilityResolvedOut) {
        if (inputs.screenSpaceOcclusion != nullptr) {
            inputs.screenSpaceOcclusion->setInactive();
        }
        if (inputs.sdfGlobalIlluminationRenderer != nullptr) {
            inputs.sdfGlobalIlluminationRenderer->setInactive();
        }
    }

    cascadeShadowUniformsOut = shadowPlan.shaderUniforms;
    glm::vec4 halfResolutionScaleAndFlags{0.0f, 0.0f, 0.0f, 0.0f};
    if (inputs.screenSpaceOcclusion != nullptr && inputs.screenSpaceOcclusion->isActiveThisFrame()) {
        halfResolutionScaleAndFlags = inputs.screenSpaceOcclusion->samplingCoordinateScaleAndActive();
    }
    if (inputs.sdfGlobalIlluminationRenderer != nullptr && inputs.sdfGlobalIlluminationRenderer->isActiveThisFrame()) {
        const glm::vec2 globalIlluminationScale = inputs.sdfGlobalIlluminationRenderer->samplingCoordinateScale();
        halfResolutionScaleAndFlags.x = globalIlluminationScale.x;
        halfResolutionScaleAndFlags.y = globalIlluminationScale.y;
        halfResolutionScaleAndFlags.w = 1.0f;
    }
    cascadeShadowUniformsOut.screenOcclusionCoordinateScaleAndActive = halfResolutionScaleAndFlags;
    return true;
}

} // namespace derivean::render::world
