#include "planet-surface/fn/RecordPlanetSurfaceRenderPass.hpp"

#include "archetype-instances/fn/StreamNearFieldArchetypeInstances.hpp"
#include "archetype-instances/service/ArchetypeInstanceRenderer.hpp"
#include "gpu-fluid/service/GpuFluidRenderer.hpp"
#include "gpu-meshlets/service/GpuTerrainMeshletRenderer.hpp"
#include "planet-surface/service/DynamicSurfaceVoxelRenderer.hpp"
#include "planet-surface/service/VolumetricPlumeRenderer.hpp"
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
        const std::uint32_t dirtyClipmapRingMask = sdfRenderer.lastDirtyClipmapRingMask();
        const SurfaceFrameIdentity& frameIdentity = sdfRenderer.activeFrameIdentity();
        SDL_GPUBuffer* columnContextBuffer = sdfRenderer.columnContextClipmapBuffer();
        const sparseSdf::SparseSdfGridUniforms& gridUniforms = sdfRenderer.activeGridUniforms();
        accumulatedGpuUploadMilliseconds += sdfRenderer.lastBakeEncodeMilliseconds();

        if (inputs.gpuTerrainMeshletRenderer != nullptr) {
            if (!inputs.gpuTerrainMeshletRenderer->synthesizeDirtyRings(
                    inputs.commandBuffer, inputs.explorer->chartMeters, inputs.radiusMeters, gridUniforms,
                    columnContextBuffer, frameIdentity, dirtyClipmapRingMask)) {
                return false;
            }
            accumulatedGpuUploadMilliseconds += inputs.gpuTerrainMeshletRenderer->lastSynthesisEncodeMilliseconds();
        }

        if (inputs.gpuFluidRenderer != nullptr) {
            if (!inputs.gpuFluidRenderer->synthesizeDirtyRings(inputs.commandBuffer, inputs.explorer->chartMeters,
                                                               inputs.radiusMeters, gridUniforms, columnContextBuffer,
                                                               sdfRenderer.columnContextClipmapState(), frameIdentity,
                                                               dirtyClipmapRingMask)) {
                return false;
            }
            accumulatedGpuUploadMilliseconds += inputs.gpuFluidRenderer->lastSynthesisEncodeMilliseconds();
        }

        if (inputs.archetypeInstanceRenderer != nullptr && inputs.nearFieldInstanceCache != nullptr) {
            if (!archetypeInstances::streamAndUploadNearFieldArchetypeInstances(
                    inputs.commandBuffer, *inputs.explorer, inputs.relief, inputs.radiusMeters,
                    sdfRenderer.columnContextClipmapState(), frameIdentity, inputs.workQueue,
                    *inputs.nearFieldInstanceCache, *inputs.archetypeInstanceRenderer)) {
                return false;
            }
            accumulatedGpuUploadMilliseconds += inputs.archetypeInstanceRenderer->lastUploadMilliseconds();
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
        (inputs.sparseSignedDistanceRenderer != nullptr ? inputs.sparseSignedDistanceRenderer->lastUploadedBytes()
                                                        : 0U) +
        (inputs.archetypeInstanceRenderer != nullptr ? inputs.archetypeInstanceRenderer->lastUploadedBytes() : 0U);
    return true;
}

} // namespace derivean::render::world
