// Cohesive pass-recording header (353 lines): sequences 4-cascade GPU macro shadows, 2-pass Reversed-Z Hi-Z
// Visibility Buffer opaque rasterization (Band A Sparse SDF + Band A 3D Surfels + Band B/C GPU Meshlets + Opaque
// Fluid + Dynamic Voxels), analytical Visibility Buffer compute resolve, SSAO, and Band A 1-bounce SDF GI.
#pragma once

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
                                              const glm::vec3& observerChartMeters, SurfaceDepthPassMode depthPassMode,
                                              std::uint32_t cascadeIndex) noexcept {
    if (inputs.gpuTerrainMeshletRenderer != nullptr && inputs.gpuTerrainMeshletRenderer->isReadyForCurrentFrame()) {
        inputs.gpuTerrainMeshletRenderer->drawShadowCascade(depthRenderPass, commandBuffer, passUniforms,
                                                            observerChartMeters, cascadeIndex);
        if (inputs.gpuFluidRenderer != nullptr && inputs.gpuFluidRenderer->hasDrawableOpaqueFluid()) {
            inputs.gpuFluidRenderer->drawOpaqueShadowCascade(
                depthRenderPass, commandBuffer, passUniforms,
                inputs.gpuTerrainMeshletRenderer->staticMeshletIndexBuffer(), cascadeIndex);
        }
    }
    if (inputs.dynamicVoxelRenderer != nullptr && inputs.dynamicVoxelRenderer->uploadedInstanceCount() != 0U) {
        inputs.dynamicVoxelRenderer->drawDepthOnly(depthRenderPass, commandBuffer, passUniforms, depthPassMode);
    }
    if (inputs.prismaticColumnMeshletRenderer != nullptr &&
        inputs.prismaticColumnMeshletRenderer->isActiveForCurrentFrame()) {
        inputs.prismaticColumnMeshletRenderer->drawShadowCascade(depthRenderPass, commandBuffer, passUniforms,
                                                                 cascadeIndex);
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
    const bool hasSparseSdfBandA = inputs.sparseSignedDistanceRenderer != nullptr &&
                                   inputs.sparseSignedDistanceRenderer->isActiveForCurrentFrame();
    const bool hasPrismaticColumns = inputs.prismaticColumnMeshletRenderer != nullptr &&
                                     inputs.prismaticColumnMeshletRenderer->isActiveForCurrentFrame();
    const bool hasShadowGeometry = hasOpaqueTerrain || hasOpaqueFluid || hasDynamicVoxels || hasPrismaticColumns;
    const bool hasOpaqueGeometry =
        hasOpaqueTerrain || hasOpaqueFluid || hasDynamicVoxels || hasSparseSdfBandA || hasPrismaticColumns;
    const bool hasResolvedDepthExtent = resolvedDepthWidthPixels > 0U && resolvedDepthHeightPixels > 0U;
    const float farPlaneMeters = 4.0f * static_cast<float>(engine::surfaceExplorer::outerSurfaceChartExtentMeters);

    CascadeShadowFramePlan shadowPlan = buildCascadeShadowFramePlan(
        preparedFrame.explorerView, preparedFrame.cameraViewUp, preparedFrame.verticalFieldOfViewRadians,
        preparedFrame.aspectRatio, surfaceUniforms);
    if (!hasShadowGeometry) {
        shadowPlan.shadowPassActive = false;
        shadowPlan.shaderUniforms.activeAndBlendParameters.x = 0.0f;
    }

    const float bandACutoutRadiusMeters =
        hasSparseSdfBandA ? inputs.sparseSignedDistanceRenderer->activeBandACutoutRadiusMeters() : 0.0f;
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
        const bool usePreviousFrameHiZ =
            hasOpaqueTerrain && visibilityRenderer.hasValidPreviousHiZ(
                                    currentFrameIdentity, currentEyeProjectedMeters, currentCameraLookUnit,
                                    options.viewport, resolvedDepthWidthPixels, resolvedDepthHeightPixels);
        if (hasOpaqueTerrain && inputs.gpuTerrainMeshletRenderer != nullptr) {
            if (!inputs.gpuTerrainMeshletRenderer->cullCameraPassOneAndShadows(
                    inputs.commandBuffer, surfaceUniforms, shadowPlan, observerChartMeters, bandACutoutRadiusMeters,
                    cascadeShadowNearPlaneMeters, farPlaneMeters, usePreviousFrameHiZ,
                    visibilityRenderer.hiZPyramidTexture(), visibilityRenderer.hiZWidthPixels(),
                    visibilityRenderer.hiZHeightPixels(), visibilityRenderer.hiZPyramidMipCount(),
                    visibilityRenderer.hiZPreviousViewProjectionMatrix(),
                    visibilityRenderer.hiZPreviousEyeProjectedMeters(), options.viewport)) {
                return false;
            }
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

        if (hasOpaqueTerrain && inputs.gpuTerrainMeshletRenderer != nullptr &&
            inputs.sparseSignedDistanceRenderer != nullptr) {
            inputs.gpuTerrainMeshletRenderer->attachVisibilityChannelBindings(
                channelBindings, inputs.sparseSignedDistanceRenderer->columnContextClipmapBuffer(),
                inputs.sparseSignedDistanceRenderer->stackRecipesBuffer(),
                inputs.sparseSignedDistanceRenderer->stratigraphyRecordsBuffer(),
                inputs.sparseSignedDistanceRenderer->activeGridUniforms());
        }
        if (hasPrismaticColumns && inputs.prismaticColumnMeshletRenderer != nullptr &&
            inputs.sparseSignedDistanceRenderer != nullptr) {
            inputs.prismaticColumnMeshletRenderer->attachVisibilityChannelBindings(
                channelBindings, inputs.sparseSignedDistanceRenderer->columnContextClipmapBuffer(),
                inputs.sparseSignedDistanceRenderer->activeGridUniforms());
        }
        if (hasOpaqueFluid && inputs.gpuFluidRenderer != nullptr && inputs.gpuTerrainMeshletRenderer != nullptr) {
            inputs.gpuFluidRenderer->attachOpaqueVisibilityChannelBindings(
                channelBindings, inputs.gpuTerrainMeshletRenderer->staticMeshletIndexBuffer());
        }
        std::uint32_t dynamicVoxelFirstDrawIdentifier = 0U;
        if (hasDynamicVoxels && inputs.dynamicVoxelRenderer != nullptr) {
            dynamicVoxelFirstDrawIdentifier =
                inputs.dynamicVoxelRenderer->collectVisibilityDraws(drawRecords, channelBindings);
        }

        if (channelBindings.activeChannelMask != 0U || hasSparseSdfBandA) {
            if (!visibilityRenderer.uploadDrawRecords(inputs.commandBuffer, drawRecords)) {
                return false;
            }
            const auto visibilityStarted = std::chrono::steady_clock::now();
            SDL_GPURenderPass* visibilityPass =
                visibilityRenderer.beginVisibilityRenderPass(inputs.commandBuffer, options.viewport);
            if (visibilityPass == nullptr) {
                return false;
            }
            if (hasOpaqueTerrain && inputs.gpuTerrainMeshletRenderer != nullptr) {
                inputs.gpuTerrainMeshletRenderer->drawVisibilityPassOne(visibilityPass, inputs.commandBuffer,
                                                                        surfaceUniforms, observerChartMeters,
                                                                        bandACutoutRadiusMeters);
                if (hasOpaqueFluid && inputs.gpuFluidRenderer != nullptr) {
                    inputs.gpuFluidRenderer->drawOpaqueVisibility(
                        visibilityPass, inputs.commandBuffer, surfaceUniforms,
                        inputs.gpuTerrainMeshletRenderer->staticMeshletIndexBuffer());
                }
            }
            if (hasDynamicVoxels && inputs.dynamicVoxelRenderer != nullptr) {
                inputs.dynamicVoxelRenderer->drawVisibility(
                    visibilityPass, inputs.commandBuffer, surfaceUniforms,
                    visibilityRenderer.pipelines().dynamicVoxelVisibilityPipeline, dynamicVoxelFirstDrawIdentifier);
            }
            if (hasPrismaticColumns && inputs.prismaticColumnMeshletRenderer != nullptr) {
                inputs.prismaticColumnMeshletRenderer->drawVisibility(visibilityPass, inputs.commandBuffer,
                                                                      surfaceUniforms);
            }
            SDL_EndGPURenderPass(visibilityPass);

            if (!visibilityRenderer.recordSyncVisibilityDepthPass(inputs.commandBuffer, cameraFrameUniforms)) {
                return false;
            }

            // 2-Pass Hi-Z disocclusion recovery: build current Pass 1 Hi-Z, re-test Pass 1 occluded candidates, and
            // rasterize any newly disoccluded meshlets with LOADOP_LOAD so camera rotation/teleports have ZERO holes!
            if (hasOpaqueTerrain && inputs.gpuTerrainMeshletRenderer != nullptr &&
                inputs.gpuTerrainMeshletRenderer->usedTwoPassHiZThisFrame()) {
                if (!visibilityRenderer.recordBuildHiZPyramidPass(inputs.commandBuffer)) {
                    return false;
                }
                if (!inputs.gpuTerrainMeshletRenderer->cullCameraPassTwoDisoccluded(
                        inputs.commandBuffer, surfaceUniforms, observerChartMeters, bandACutoutRadiusMeters,
                        cascadeShadowNearPlaneMeters, farPlaneMeters, visibilityRenderer.hiZPyramidTexture(),
                        visibilityRenderer.hiZWidthPixels(), visibilityRenderer.hiZHeightPixels(),
                        visibilityRenderer.hiZPyramidMipCount(), options.viewport)) {
                    return false;
                }
                SDL_GPURenderPass* overlayPass =
                    visibilityRenderer.beginVisibilityOverlayRenderPass(inputs.commandBuffer, options.viewport);
                if (overlayPass == nullptr) {
                    return false;
                }
                inputs.gpuTerrainMeshletRenderer->drawVisibilityPassTwo(
                    overlayPass, inputs.commandBuffer, surfaceUniforms, observerChartMeters, bandACutoutRadiusMeters);
                SDL_EndGPURenderPass(overlayPass);
                if (!visibilityRenderer.recordSyncVisibilityDepthPass(inputs.commandBuffer, cameraFrameUniforms)) {
                    return false;
                }
            }
            visibilityRenderer.setLastVisibilityPassEncodeMilliseconds(
                std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - visibilityStarted)
                    .count());

            // Phase 2 (#615) Band A Sparse 3D SDF Compute Raymarching merges Channel 6 into visibilityDepthBuffer,
            // visibilityPayloadTexture, and resolvedSurfaceBuffer BEFORE Final Hi-Z, GTAO, and channel resolve!
            if (hasSparseSdfBandA) {
                if (!inputs.sparseSignedDistanceRenderer->recordRaymarchVisibilityPass(
                        inputs.commandBuffer, visibilityRenderer.resources(), cameraFrameUniforms, surfaceUniforms)) {
                    return false;
                }
            }

            // Build Final Reversed-Z Hi-Z Pyramid from complete merged opaque depth (Band A + Band B/C + Opaque Fluid
            // + Dynamic Voxels) — shared by translucent fluid cull, next frame Pass 1, and Phase 3 (#616) 3D Surfels!
            if (!visibilityRenderer.recordBuildHiZPyramidPass(inputs.commandBuffer)) {
                return false;
            }
            visibilityRenderer.stageHiZFrameCommit(surfaceUniforms.viewProjection, currentEyeProjectedMeters,
                                                   currentCameraLookUnit, currentFrameIdentity, options.viewport);

            // Phase 3 (#616) Band A 3D Surfels: Frustum + Current-Frame Hi-Z cull -> 2-subpass 32-bit small-surfel
            // rasterizer + 16x16 screen-tile groupshared large-surfel rasterizer -> Channel 7 resolve BEFORE GTAO!
            const bool hasGpuSurfels = options.enableThreeDimensionalSurfels && hasSparseSdfBandA &&
                                       inputs.gpuSurfelRenderer != nullptr &&
                                       inputs.gpuSurfelRenderer->isActiveForCurrentFrame();
            if (hasGpuSurfels) {
                if (!visibilityRenderer.ensureSurfelWinnerBuffer() ||
                    !inputs.gpuSurfelRenderer->recordSurfelVisibilityPasses(
                        inputs.commandBuffer, visibilityRenderer.resources(), cameraFrameUniforms, surfaceUniforms,
                        *inputs.sparseSignedDistanceRenderer, visibilityRenderer.hiZPyramidTexture(),
                        visibilityRenderer.hiZWidthPixels(), visibilityRenderer.hiZHeightPixels(),
                        visibilityRenderer.hiZPyramidMipCount(), cascadeShadowNearPlaneMeters, farPlaneMeters,
                        options.viewport)) {
                    return false;
                }
            }

            // Band A Pass 3: Half-res 3D SDF cone shadow + crevice AO runs AFTER Channel 7 3D Surfel resolve so both
            // Channel 6 Band A terrain and Channel 7 surfels/vegetation tufts receive volumetric shadowing.
            if (hasSparseSdfBandA) {
                if (!inputs.sparseSignedDistanceRenderer->recordConeLightingPass(
                        inputs.commandBuffer, visibilityRenderer.resources(), cameraFrameUniforms, surfaceUniforms)) {
                    return false;
                }
            }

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

            // Prepare opaque half-res motion vectors & disocclusion confidence (#620) before Band A SDF GI (#621)
            // so GI reuses exact camera reprojection and non-water scenes execute motion vectors only once per frame.
            if (temporalFrame.active && inputs.temporalAntialiasingRenderer != nullptr) {
                if (!inputs.temporalAntialiasingRenderer->recordOpaqueMotionVectorsPass(
                        inputs.commandBuffer, temporalFrame, cameraFrameUniforms,
                        visibilityRenderer.visibilityDepthBuffer(), true)) {
                    return false;
                }
            }
            if (inputs.sdfGlobalIlluminationRenderer != nullptr) {
                if (options.sdfGlobalIlluminationEnabled && hasSparseSdfBandA) {
                    if (!inputs.sdfGlobalIlluminationRenderer->recordPasses(
                            inputs.commandBuffer, visibilityRenderer.resources(), cameraFrameUniforms, surfaceUniforms,
                            *inputs.sparseSignedDistanceRenderer, inputs.surfaceClipmap, temporalFrame,
                            inputs.temporalAntialiasingRenderer)) {
                        return false;
                    }
                } else {
                    inputs.sdfGlobalIlluminationRenderer->setInactive();
                }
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
