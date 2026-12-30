#include "planet-surface/fn/RecordPlanetSurfaceRenderPass.hpp"

#include "planet-surface/constant/SurfaceUploadBudgetConstants.hpp"
#include "planet-surface/service/DynamicSurfaceVoxelRenderer.hpp"
#include "planet-surface/service/VolumetricPlumeRenderer.hpp"
#include "sparse-sdf/service/SparseSignedDistanceRenderer.hpp"
#include "terrain-tile-manager/service/TerrainTileManager.hpp"

#include <chrono>

namespace derivean::render::world {

bool uploadPlanetSurfaceFrameResources(const PlanetSurfaceUploadInputs& inputs, std::size_t& uploadedGeometryBytesOut,
                                       double* uploadedGpuMillisecondsOut) {
    uploadedGeometryBytesOut = 0U;
    if (uploadedGpuMillisecondsOut != nullptr) {
        *uploadedGpuMillisecondsOut = 0.0;
    }

    terrainTileManager::TerrainTileManager& terrainTileManager = *inputs.terrainTileManager;
    DynamicSurfaceVoxelRenderer& dynamicVoxelRenderer = *inputs.dynamicVoxelRenderer;
    VolumetricPlumeRenderer& volumetricPlumeRenderer = *inputs.volumetricPlumeRenderer;

    double accumulatedGpuUploadMilliseconds = 0.0;
    const double uploadBudgetMilliseconds =
        inputs.allowProgressiveChunkStreaming ? maximumProgressiveSurfaceGpuUploadMilliseconds : -1.0;

    if (!terrainTileManager.prepareAndUploadFrame(
            inputs.commandBuffer, *inputs.explorer, inputs.relief, inputs.radiusMeters, *inputs.surfaceUniforms,
            inputs.oceanWaveFieldSnapshot, inputs.workQueue, inputs.allowProgressiveChunkStreaming,
            inputs.landingGeneration, uploadBudgetMilliseconds, &accumulatedGpuUploadMilliseconds)) {
        terrainTileManager.finishSubmission(false);
        return false;
    }

    if (inputs.sparseSignedDistanceRenderer != nullptr) {
        if (!inputs.sparseSignedDistanceRenderer->prepareAndBakeFrame(
                inputs.commandBuffer, *inputs.explorer, inputs.relief, inputs.radiusMeters, *inputs.surfaceUniforms,
                inputs.workQueue, inputs.allowProgressiveChunkStreaming, inputs.landingGeneration)) {
            terrainTileManager.finishSubmission(false);
            inputs.sparseSignedDistanceRenderer->finishSubmission(false);
            return false;
        }
        accumulatedGpuUploadMilliseconds += inputs.sparseSignedDistanceRenderer->lastBakeEncodeMilliseconds();
    }

    const auto dynamicUploadStarted = std::chrono::steady_clock::now();
    if (!dynamicVoxelRenderer.uploadInstances(inputs.commandBuffer, *inputs.explorer, *inputs.explorerView,
                                              inputs.radiusMeters, inputs.drawOptions->dynamicVoxels) ||
        !volumetricPlumeRenderer.uploadInstances(inputs.commandBuffer, *inputs.explorer, *inputs.explorerView,
                                                 inputs.radiusMeters, inputs.drawOptions->volumetricPlumes)) {
        terrainTileManager.finishSubmission(false);
        dynamicVoxelRenderer.finishSubmission(false);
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
        terrainTileManager.lastUploadedGeometryBytes() + (inputs.sparseSignedDistanceRenderer != nullptr
                                                              ? inputs.sparseSignedDistanceRenderer->lastUploadedBytes()
                                                              : 0U);
    return true;
}

} // namespace derivean::render::world
