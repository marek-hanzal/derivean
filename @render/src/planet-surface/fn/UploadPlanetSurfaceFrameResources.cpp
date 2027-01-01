#include "planet-surface/fn/RecordPlanetSurfaceRenderPass.hpp"

#include "gpu-fluid/service/GpuFluidRenderer.hpp"
#include "gpu-meshlets/service/GpuTerrainMeshletRenderer.hpp"
#include "gpu-surfels/service/GpuSurfelRenderer.hpp"
#include "planet-surface/service/DynamicSurfaceVoxelRenderer.hpp"
#include "planet-surface/service/VolumetricPlumeRenderer.hpp"
#include "prismatic-meshlets/service/PrismaticColumnMeshletRenderer.hpp"
#include "sparse-sdf/service/SparseSignedDistanceRenderer.hpp"

#include <chrono>

namespace derivean::render::world {

bool uploadPlanetSurfaceFrameResources(const PlanetSurfaceUploadInputs& inputs, std::size_t& uploadedGeometryBytesOut,
                                       double* uploadedGpuMillisecondsOut) {
    uploadedGeometryBytesOut = 0U;
    if (uploadedGpuMillisecondsOut != nullptr) {
        *uploadedGpuMillisecondsOut = 0.0;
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

        if (inputs.gpuTerrainMeshletRenderer != nullptr) {
            if (!inputs.gpuTerrainMeshletRenderer->synthesizeDirtyRings(
                    inputs.commandBuffer, inputs.explorer->chartMeters, inputs.radiusMeters, gridUniforms,
                    columnContextBuffer, frameIdentity, terrainMeshletDirtyRingMask, inputs.liveMesoTilePoolBindings)) {
                return false;
            }
            accumulatedGpuUploadMilliseconds += inputs.gpuTerrainMeshletRenderer->lastSynthesisEncodeMilliseconds();
        }

        if (inputs.prismaticColumnMeshletRenderer != nullptr) {
            if (!inputs.prismaticColumnMeshletRenderer->prepareAndBuildFrame(
                    inputs.commandBuffer, gridUniforms, sdfRenderer.columnContextClipmapState(), columnContextBuffer,
                    sdfRenderer.stackRecipesBuffer(), *inputs.surfaceUniforms, sdfRenderer.isActiveForCurrentFrame())) {
                return false;
            }
            accumulatedGpuUploadMilliseconds += inputs.prismaticColumnMeshletRenderer->lastBuildEncodeMilliseconds();
        }

        if (inputs.gpuFluidRenderer != nullptr) {
            if (!inputs.gpuFluidRenderer->synthesizeDirtyRings(
                    inputs.commandBuffer, inputs.explorer->chartMeters, inputs.radiusMeters, gridUniforms,
                    columnContextBuffer, sdfRenderer.columnContextClipmapState(), frameIdentity, dirtyFluidRingMask)) {
                return false;
            }
            accumulatedGpuUploadMilliseconds += inputs.gpuFluidRenderer->lastSynthesisEncodeMilliseconds();
        }

        if (inputs.gpuSurfelRenderer != nullptr) {
            if (inputs.drawOptions->enableThreeDimensionalSurfels) {
                if (!inputs.gpuSurfelRenderer->prepareAndScatterFrame(inputs.commandBuffer, sdfRenderer)) {
                    return false;
                }
                accumulatedGpuUploadMilliseconds += inputs.gpuSurfelRenderer->lastScatterEncodeMilliseconds();
            } else {
                inputs.gpuSurfelRenderer->setInactiveForCurrentFrame();
            }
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
