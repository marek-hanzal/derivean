#pragma once

#include "meso-evolution/schema/LiveMesoSurfaceTilePoolBindings.hpp"
#include "planet-surface/schema/PlanetSurfaceDrawOptions.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-explorer/schema/SurfaceExplorerView.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <SDL3/SDL_gpu.h>
#include <SDL3/SDL_rect.h>
#include <cstdint>
#include <optional>

namespace derivean::core {
class WorkQueue;
}

namespace derivean::render {
namespace gpuFluid {
class GpuFluidRenderer;
}

namespace unifiedFluid {
class UnifiedFluidPipelineRenderer;
}

namespace gpuSurfels {
class GpuSurfelRenderer;
}

namespace prismaticMeshlets {
class PrismaticColumnMeshletRenderer;
}

namespace adaptiveTerrain {
class AdaptiveTerrainRenderer;
}

namespace sparseSdf {
class SparseSignedDistanceRenderer;
}

namespace visibilityBuffer {
class VisibilityBufferRenderer;
}

namespace world {

class DynamicSurfaceVoxelRenderer;
class VolumetricPlumeRenderer;

// Bundled non-owning inputs for GPU meshlet synthesis, GPU fluid synthesis, GPU 3D surfel scatter,
// dynamic voxel, and volumetric plume GPU uploads.
struct PlanetSurfaceUploadInputs {
    SDL_GPUDevice* device = nullptr;
    SDL_GPUCommandBuffer* commandBuffer = nullptr;
    std::uint64_t landingGeneration = 0U;
    bool allowProgressiveChunkStreaming = false;
    terrain::meso_evolution::LiveMesoSurfaceTilePoolBindings liveMesoTilePoolBindings{};
    sparseSdf::SparseSignedDistanceRenderer* sparseSignedDistanceRenderer = nullptr;
    adaptiveTerrain::AdaptiveTerrainRenderer* adaptiveTerrainRenderer = nullptr;
    prismaticMeshlets::PrismaticColumnMeshletRenderer* prismaticColumnMeshletRenderer = nullptr;
    gpuFluid::GpuFluidRenderer* gpuFluidRenderer = nullptr;
    unifiedFluid::UnifiedFluidPipelineRenderer* unifiedFluidRenderer = nullptr;
    gpuSurfels::GpuSurfelRenderer* gpuSurfelRenderer = nullptr;
    DynamicSurfaceVoxelRenderer* dynamicVoxelRenderer = nullptr;
    VolumetricPlumeRenderer* volumetricPlumeRenderer = nullptr;
    const visibilityBuffer::VisibilityBufferRenderer* visibilityBufferRenderer = nullptr;
    const engine::surfaceExplorer::SurfaceExplorer* explorer = nullptr;
    const engine::surfaceExplorer::SurfaceExplorerView* explorerView = nullptr;
    const engine::surfaceExplorer::SurfaceRelief* relief = nullptr;
    const PlanetSurfaceUniforms* surfaceUniforms = nullptr;
    core::WorkQueue* workQueue = nullptr;
    double radiusMeters = 0.0;
    float verticalFieldOfViewRadians = 1.04719755f;
    std::uint32_t viewportHeightPixels = 720U;
    std::uint32_t depthTargetWidthPixels = 0U;
    std::uint32_t depthTargetHeightPixels = 0U;
    std::optional<SDL_Rect> activeSceneViewport{};
    const PlanetSurfaceDrawOptions* drawOptions = nullptr;
};

} // namespace world
} // namespace derivean::render
