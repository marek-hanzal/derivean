#pragma once

#include "planet-surface/schema/PlanetSurfaceDrawOptions.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "planet-surface/schema/PlanetSurfaceUploadState.hpp"
#include "planet-surface/schema/SurfaceGeometryGpuBuffer.hpp"
#include "surface-chunk-cache/schema/CachedSurfaceChunkGeometry.hpp"
#include "surface-chunk-cache/schema/SurfaceChunkCacheKey.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-explorer/schema/SurfaceExplorerView.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstdint>
#include <glm/vec4.hpp>
#include <span>

namespace derivean::core {
class WorkQueue;
}

namespace derivean::render::world {

class BreaklineMeshletRenderer;
class DynamicSurfaceVoxelRenderer;
class HorizonEnvelopeRenderer;
class VolumetricPlumeRenderer;
class VolumetricTerrainRenderer;

// Bundled non-owning inputs for uploading per-frame three-band terrain, surface chunks, voxels, and plumes.
struct PlanetSurfaceUploadInputs {
    SDL_GPUDevice* device = nullptr;
    SDL_GPUCommandBuffer* commandBuffer = nullptr;
    std::span<const glm::vec4> staticChunks{};
    std::span<const glm::vec4> volumetricCandidateChunks{};
    std::span<const SurfaceChunkCacheKey> staticFallbackAncestors{};
    std::span<const CachedSurfaceChunkGeometry* const> resolvedStaticEntries{};
    std::span<const CachedSurfaceChunkGeometry* const> resolvedDynamicEntries{};
    bool staticTransitionsUpdated = false;
    bool dynamicChanged = false;
    std::uint64_t currentStaticEpoch = 0U;
    std::uint64_t landingGeneration = 0U;
    bool allowProgressiveChunkStreaming = false;
    PlanetSurfaceUploadState* uploadState = nullptr;
    SurfaceGeometryGpuBuffer* staticGeometryBuffer = nullptr;
    SurfaceGeometryGpuBuffer* dynamicGeometryBuffer = nullptr;
    VolumetricTerrainRenderer* volumetricTerrainRenderer = nullptr;
    BreaklineMeshletRenderer* breaklineMeshletRenderer = nullptr;
    HorizonEnvelopeRenderer* horizonEnvelopeRenderer = nullptr;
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

} // namespace derivean::render::world
