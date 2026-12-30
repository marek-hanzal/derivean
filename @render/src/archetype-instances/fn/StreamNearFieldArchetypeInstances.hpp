#pragma once

#include "archetype-instances/schema/CompiledTileArchetypeInstances.hpp"
#include "archetype-instances/service/ArchetypeInstanceRenderer.hpp"
#include "planet-surface/schema/SurfaceFrameIdentity.hpp"
#include "sparse-sdf/schema/ColumnContextClipmapState.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <unordered_map>
#include <vector>

namespace derivean::render::archetypeInstances {

struct NearFieldInstanceTileKey {
    std::int32_t tileGridX = 0;
    std::int32_t tileGridZ = 0;

    [[nodiscard]] bool operator==(const NearFieldInstanceTileKey&) const noexcept = default;
};

struct NearFieldInstanceTileKeyHash {
    [[nodiscard]] std::size_t operator()(const NearFieldInstanceTileKey& key) const noexcept {
        const std::uint64_t packed = (static_cast<std::uint64_t>(static_cast<std::uint32_t>(key.tileGridX)) << 32U) |
                                     static_cast<std::uint64_t>(static_cast<std::uint32_t>(key.tileGridZ));
        return std::hash<std::uint64_t>{}(packed);
    }
};

struct NearFieldInstanceTileEntry {
    std::shared_ptr<CompiledTileArchetypeInstances> compiledInstances;
    std::uint64_t lastUsedFrame = 0U;
};

// Lightweight self-contained near-field (0..120 m) micro-clutter tile cache attached directly to PlanetSurfaceRenderer
// until Issue #616 replaces procedural mesh clutter with 3D surfels (zero dependency on legacy terrain-tile-manager).
struct NearFieldArchetypeInstanceCache {
    world::SurfaceFrameIdentity activeFrameIdentity{};
    std::unordered_map<NearFieldInstanceTileKey, NearFieldInstanceTileEntry, NearFieldInstanceTileKeyHash> tiles;
    std::vector<const CompiledTileArchetypeInstances*> scratchCameraTiles;
    std::uint64_t frameCounter = 0U;
    double lastCompileMilliseconds = 0.0;

    void clear() noexcept {
        activeFrameIdentity = {};
        tiles.clear();
        scratchCameraTiles.clear();
        frameCounter = 0U;
        lastCompileMilliseconds = 0.0;
    }
};

[[nodiscard]] bool streamAndUploadNearFieldArchetypeInstances(
    SDL_GPUCommandBuffer* commandBuffer, const engine::surfaceExplorer::SurfaceExplorer& explorer,
    const engine::surfaceExplorer::SurfaceRelief* relief, double planetRadiusMeters,
    const sparseSdf::ColumnContextClipmapState& columnContextClipmap,
    const world::SurfaceFrameIdentity& currentFrameIdentity, core::WorkQueue* workQueue,
    NearFieldArchetypeInstanceCache& cacheInOut, ArchetypeInstanceRenderer& rendererInOut);

} // namespace derivean::render::archetypeInstances
