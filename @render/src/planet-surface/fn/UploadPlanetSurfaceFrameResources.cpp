#include "planet-surface/fn/RecordPlanetSurfaceRenderPass.hpp"

#include "adaptive-terrain/schema/AdaptiveTerrainHiZCullingInputs.hpp"
#include "adaptive-terrain/service/AdaptiveTerrainRenderer.hpp"
#include "gpu-fluid/service/GpuFluidRenderer.hpp"
#include "gpu-surfels/service/GpuSurfelRenderer.hpp"
#include "planet-surface/constant/PlanetSurfaceCameraConstants.hpp"
#include "planet-surface/service/DynamicSurfaceVoxelRenderer.hpp"
#include "planet-surface/service/VolumetricPlumeRenderer.hpp"
#include "prismatic-meshlets/service/PrismaticColumnMeshletRenderer.hpp"
#include "sparse-sdf/service/SparseSignedDistanceRenderer.hpp"
#include "unified-fluid/service/UnifiedFluidPipelineRenderer.hpp"
#include "visibility-buffer/fn/HierarchicalDepthPyramidHelpers.hpp"
#include "visibility-buffer/service/VisibilityBufferRenderer.hpp"

#include <chrono>
#include <glm/vec3.hpp>

namespace derivean::render::world {

bool uploadPlanetSurfaceFrameResources(const PlanetSurfaceUploadInputs& inputs, std::size_t& uploadedGeometryBytesOut,
                                       double* uploadedGpuMillisecondsOut) {
    uploadedGeometryBytesOut = 0U;
    if (uploadedGpuMillisecondsOut != nullptr) {
        *uploadedGpuMillisecondsOut = 0.0;
    }
    if (inputs.explorer == nullptr || inputs.explorerView == nullptr || inputs.drawOptions == nullptr ||
        inputs.dynamicVoxelRenderer == nullptr || inputs.volumetricPlumeRenderer == nullptr) {
        return false;
    }

    DynamicSurfaceVoxelRenderer& dynamicVoxelRenderer = *inputs.dynamicVoxelRenderer;
    VolumetricPlumeRenderer& volumetricPlumeRenderer = *inputs.volumetricPlumeRenderer;
    double accumulatedGpuUploadMilliseconds = 0.0;

    if (inputs.sparseSignedDistanceRenderer != nullptr &&
        inputs.sparseSignedDistanceRenderer->hasValidColumnContextClipmap()) {
        const auto& sdfRenderer = *inputs.sparseSignedDistanceRenderer;
        const std::uint32_t mutatedSolidRingMask = sdfRenderer.lastMutatedSolidClipmapRingMask();
        const std::uint32_t terrainMeshletDirtyRingMask =
            mutatedSolidRingMask | sdfRenderer.columnContextClipmapState().lastScrolledRingMask;
        const std::uint32_t dirtyFluidRingMask =
            terrainMeshletDirtyRingMask | sdfRenderer.lastDirtyFluidClipmapRingMask();
        const SurfaceFrameIdentity& frameIdentity = sdfRenderer.activeFrameIdentity();
        SDL_GPUBuffer* columnContextBuffer = sdfRenderer.columnContextClipmapBuffer();
        const terrain::sparseSdf::SparseSdfGridUniforms& gridUniforms = sdfRenderer.activeGridUniforms();
        accumulatedGpuUploadMilliseconds += sdfRenderer.lastBakeEncodeMilliseconds();

        // Unified single-tree GPU adaptive quadtree terrain (0.5 m .. 524 km) with previous-frame conservative Hi-Z.
        if (inputs.adaptiveTerrainRenderer != nullptr && inputs.surfaceUniforms != nullptr) {
            adaptiveTerrain::AdaptiveTerrainHiZCullingInputs hiZCullingInputs{};
            if (inputs.visibilityBufferRenderer != nullptr && inputs.depthTargetWidthPixels > 0U &&
                inputs.depthTargetHeightPixels > 0U &&
                inputs.visibilityBufferRenderer->hiZPyramidTexture() != nullptr) {
                const glm::vec3 currentEyeProjectedMeters{inputs.surfaceUniforms->eyeMetersAndRadius};
                const glm::vec3 currentCameraLookUnit{inputs.explorerView->look};
                const std::uint32_t activeViewportHeightPixels =
                    (inputs.activeSceneViewport && inputs.activeSceneViewport->h > 0)
                        ? static_cast<std::uint32_t>(inputs.activeSceneViewport->h)
                        : inputs.depthTargetHeightPixels;
                if (inputs.visibilityBufferRenderer->hasValidPreviousHiZ(
                        frameIdentity, currentEyeProjectedMeters, currentCameraLookUnit, inputs.activeSceneViewport,
                        inputs.depthTargetWidthPixels, inputs.depthTargetHeightPixels)) {
                    float eyeDisplacementMeters = 0.0f;
                    const float guardBandPixels = visibilityBuffer::detail::computeTemporalHiZGuardBandPixels(
                        currentEyeProjectedMeters, inputs.visibilityBufferRenderer->hiZPreviousEyeProjectedMeters(),
                        currentCameraLookUnit, inputs.visibilityBufferRenderer->hiZPreviousCameraLookUnit(),
                        activeViewportHeightPixels, eyeDisplacementMeters);
                    hiZCullingInputs = adaptiveTerrain::AdaptiveTerrainHiZCullingInputs{
                        .previousHiZPyramidTexture = inputs.visibilityBufferRenderer->hiZPyramidTexture(),
                        .previousViewProjection = inputs.visibilityBufferRenderer->hiZPreviousViewProjectionMatrix(),
                        .previousEyeProjectedMeters = inputs.visibilityBufferRenderer->hiZPreviousEyeProjectedMeters(),
                        .previousCameraLookUnit = inputs.visibilityBufferRenderer->hiZPreviousCameraLookUnit(),
                        .previousViewport = inputs.visibilityBufferRenderer->hiZPreviousViewport(),
                        .hiZWidthPixels = inputs.visibilityBufferRenderer->hiZWidthPixels(),
                        .hiZHeightPixels = inputs.visibilityBufferRenderer->hiZHeightPixels(),
                        .hiZMipCount = inputs.visibilityBufferRenderer->hiZPyramidMipCount(),
                        .nearPlaneMeters = planetSurfaceCameraNearPlaneMeters,
                        .guardBandPixels = guardBandPixels,
                        .verticalMotionMarginMeters = eyeDisplacementMeters * 2.5f,
                        .enabled = true,
                    };
                }
            }
            if (!inputs.adaptiveTerrainRenderer->prepareAndBuildFrame(
                    inputs.commandBuffer, *inputs.surfaceUniforms, gridUniforms, columnContextBuffer,
                    inputs.liveMesoTilePoolBindings, hiZCullingInputs, inputs.radiusMeters,
                    inputs.verticalFieldOfViewRadians, inputs.viewportHeightPixels,
                    static_cast<float>(inputs.explorer->altitudeMeters))) {
                return false;
            }
            accumulatedGpuUploadMilliseconds += inputs.adaptiveTerrainRenderer->lastBuildEncodeMilliseconds();
        }
        if (inputs.gpuFluidRenderer != nullptr) {
            if (!inputs.gpuFluidRenderer->synthesizeDirtyRings(
                    inputs.commandBuffer, inputs.explorer->chartMeters, inputs.radiusMeters, gridUniforms,
                    columnContextBuffer, sdfRenderer.columnContextClipmapState(), frameIdentity, dirtyFluidRingMask)) {
                return false;
            }
            accumulatedGpuUploadMilliseconds += inputs.gpuFluidRenderer->lastSynthesisEncodeMilliseconds();
        }
        if (inputs.unifiedFluidRenderer != nullptr && inputs.drawOptions->enableUnifiedGpuFluidPipeline &&
            inputs.surfaceUniforms != nullptr) {
            const unifiedFluid::UnifiedFluidSimulationStepInputs unifiedInputs{
                .commandBuffer = inputs.commandBuffer,
                .explorer = inputs.explorer,
                .explorerView = inputs.explorerView,
                .relief = inputs.relief,
                .surfaceUniforms = inputs.surfaceUniforms,
                .sparseSdfGridUniforms = &gridUniforms,
                .columnContextClipmapBuffer = columnContextBuffer,
                .clipmapState = &sdfRenderer.columnContextClipmapState(),
                .sparseSdfBrickAtlasTexture = sdfRenderer.brickAtlasTexture(),
                .sparseSdfIndirectionClipmapTexture = sdfRenderer.indirectionClipmapTexture(),
                .sparseSdfBandAActive = sdfRenderer.isActiveForCurrentFrame(),
                .liveMesoTilePoolBindings = inputs.liveMesoTilePoolBindings,
                .frameIdentity = frameIdentity,
                .planetRadiusMeters = inputs.radiusMeters,
                .liveSurfaceElapsedSeconds = inputs.drawOptions->liveSurfaceElapsedSeconds,
                .explicitStepDeltaSecondsOverride = inputs.drawOptions->explicitUnifiedFluidStepDeltaSecondsOverride,
                .enableShallowWaterClipmap = inputs.drawOptions->enableUnifiedGpuFluidPipeline,
                .enableShorelineWavelets = inputs.drawOptions->enableShorelineWavelets,
                .enableThreeDimensionalParticles = inputs.drawOptions->enableUnifiedGpuFluidPipeline,
                .enableRefractiveCaustics = inputs.drawOptions->enableRefractiveWaterCaustics,
                .enableUnderwaterGodRays = inputs.drawOptions->enableUnderwaterGodRays,
                .forceResetSimulationState = inputs.drawOptions->forceResetUnifiedFluidSimulation,
                .materialOverride = inputs.drawOptions->unifiedFluidMaterialOverride,
                .impulseInjections = inputs.drawOptions->fluidImpulseInjections,
            };
            if (!inputs.unifiedFluidRenderer->stepSimulationAndWavelets(unifiedInputs)) {
                return false;
            }
            const unifiedFluid::UnifiedFluidTelemetry fluidTelemetry = inputs.unifiedFluidRenderer->telemetry();
            accumulatedGpuUploadMilliseconds += fluidTelemetry.layerAShallowWaterEncodeMilliseconds +
                                                fluidTelemetry.shorelineWaveletsEncodeMilliseconds +
                                                fluidTelemetry.layerBParticleSimulationEncodeMilliseconds;
        }
    }

    const auto dynamicUploadStarted = std::chrono::steady_clock::now();
    if (!dynamicVoxelRenderer.uploadInstances(inputs.commandBuffer, *inputs.explorer, *inputs.explorerView,
                                              inputs.radiusMeters, inputs.drawOptions->dynamicVoxels) ||
        !volumetricPlumeRenderer.uploadInstances(inputs.commandBuffer, *inputs.explorer, *inputs.explorerView,
                                                 inputs.radiusMeters, inputs.drawOptions->volumetricPlumes)) {
        return false;
    }
    if (!inputs.drawOptions->dynamicVoxels.empty() || !inputs.drawOptions->volumetricPlumes.empty()) {
        accumulatedGpuUploadMilliseconds +=
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - dynamicUploadStarted).count();
    }
    if (uploadedGpuMillisecondsOut != nullptr) {
        *uploadedGpuMillisecondsOut = accumulatedGpuUploadMilliseconds;
    }
    uploadedGeometryBytesOut =
        inputs.sparseSignedDistanceRenderer != nullptr ? inputs.sparseSignedDistanceRenderer->lastUploadedBytes() : 0U;
    return true;
}

} // namespace derivean::render::world
