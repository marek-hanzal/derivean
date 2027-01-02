#include "planet-surface/fn/RecordPlanetSurfaceRenderPass.hpp"

#include "adaptive-terrain/service/AdaptiveTerrainRenderer.hpp"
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

        // Unified single-tree GPU adaptive quadtree terrain (0.5 m .. 524 km, zero rings, zero Band A/B/C cutouts).
        if (inputs.adaptiveTerrainRenderer != nullptr && inputs.surfaceUniforms != nullptr) {
            if (!inputs.adaptiveTerrainRenderer->prepareAndBuildFrame(
                    inputs.commandBuffer, *inputs.surfaceUniforms, gridUniforms, columnContextBuffer,
                    inputs.liveMesoTilePoolBindings, inputs.radiusMeters, inputs.verticalFieldOfViewRadians,
                    inputs.viewportHeightPixels, static_cast<float>(inputs.explorer->altitudeMeters))) {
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
