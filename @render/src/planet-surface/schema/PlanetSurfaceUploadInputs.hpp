#pragma once

#include "archetype-instances/fn/StreamNearFieldArchetypeInstances.hpp"
#include "archetype-instances/service/ArchetypeInstanceRenderer.hpp"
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
namespace gpuFluid {
class GpuFluidRenderer;
}

namespace gpuMeshlets {
class GpuTerrainMeshletRenderer;
}

namespace sparseSdf {
class SparseSignedDistanceRenderer;
}

namespace world {

class DynamicSurfaceVoxelRenderer;
class VolumetricPlumeRenderer;

// Bundled non-owning inputs for GPU meshlet synthesis, GPU fluid synthesis, near-field clutter streaming,
// dynamic voxel, and volumetric plume GPU uploads.
struct PlanetSurfaceUploadInputs {
    SDL_GPUDevice* device = nullptr;
    SDL_GPUCommandBuffer* commandBuffer = nullptr;
    std::uint64_t landingGeneration = 0U;
    bool allowProgressiveChunkStreaming = false;
    sparseSdf::SparseSignedDistanceRenderer* sparseSignedDistanceRenderer = nullptr;
    gpuMeshlets::GpuTerrainMeshletRenderer* gpuTerrainMeshletRenderer = nullptr;
    gpuFluid::GpuFluidRenderer* gpuFluidRenderer = nullptr;
    archetypeInstances::ArchetypeInstanceRenderer* archetypeInstanceRenderer = nullptr;
    archetypeInstances::NearFieldArchetypeInstanceCache* nearFieldInstanceCache = nullptr;
    DynamicSurfaceVoxelRenderer* dynamicVoxelRenderer = nullptr;
    VolumetricPlumeRenderer* volumetricPlumeRenderer = nullptr;
    const engine::surfaceExplorer::SurfaceExplorer* explorer = nullptr;
    const engine::surfaceExplorer::SurfaceExplorerView* explorerView = nullptr;
    const engine::surfaceExplorer::SurfaceRelief* relief = nullptr;
    const PlanetSurfaceUniforms* surfaceUniforms = nullptr;
    core::WorkQueue* workQueue = nullptr;
    double radiusMeters = 0.0;
    const PlanetSurfaceDrawOptions* drawOptions = nullptr;
};

} // namespace world
} // namespace derivean::render
