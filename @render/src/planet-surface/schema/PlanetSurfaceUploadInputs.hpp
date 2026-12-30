#pragma once

#include "column-hydrosphere/schema/OceanWaveGpuFieldSnapshot.hpp"
#include "planet-surface/schema/PlanetSurfaceDrawOptions.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-explorer/schema/SurfaceExplorerView.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstdint>

namespace derivean::core {
class WorkQueue;
}

namespace derivean::render {
namespace sparseSdf {
class SparseSignedDistanceRenderer;
}

namespace terrainTileManager {
class TerrainTileManager;
}

namespace world {

class DynamicSurfaceVoxelRenderer;
class VolumetricPlumeRenderer;

// Bundled non-owning inputs for unified CDLOD TerrainTileManager, dynamic voxel, and plume GPU uploads.
struct PlanetSurfaceUploadInputs {
    SDL_GPUDevice* device = nullptr;
    SDL_GPUCommandBuffer* commandBuffer = nullptr;
    std::uint64_t landingGeneration = 0U;
    bool allowProgressiveChunkStreaming = false;
    terrainTileManager::TerrainTileManager* terrainTileManager = nullptr;
    sparseSdf::SparseSignedDistanceRenderer* sparseSignedDistanceRenderer = nullptr;
    DynamicSurfaceVoxelRenderer* dynamicVoxelRenderer = nullptr;
    VolumetricPlumeRenderer* volumetricPlumeRenderer = nullptr;
    const engine::surfaceExplorer::SurfaceExplorer* explorer = nullptr;
    const engine::surfaceExplorer::SurfaceExplorerView* explorerView = nullptr;
    const engine::surfaceExplorer::SurfaceRelief* relief = nullptr;
    const PlanetSurfaceUniforms* surfaceUniforms = nullptr;
    const simulation::columnHydrosphere::OceanWaveGpuFieldSnapshot* oceanWaveFieldSnapshot = nullptr;
    core::WorkQueue* workQueue = nullptr;
    double radiusMeters = 0.0;
    const PlanetSurfaceDrawOptions* drawOptions = nullptr;
};

} // namespace world
} // namespace derivean::render
