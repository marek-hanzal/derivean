#pragma once

#include "breakline-meshlets/schema/CompiledStratigraphicShellBlock.hpp"
#include "surface-chunk-cache/fn/HashSurfaceChunkKeys.hpp"
#include "surface-chunk-cache/schema/SurfaceChunkBoundsKey.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "three-band-terrain/schema/BreaklineMeshletGpuVertex.hpp"

#include <cstdint>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::render::world {

// Key identifying one compiled Band B adaptive meshlet tile including its coarse-neighbor border stitch bitmask.
struct BandBMeshletTileKey {
    SurfaceChunkBoundsKey boundsKey{};
    std::uint8_t coarseEdgesMask = 0U;

    [[nodiscard]] bool operator==(const BandBMeshletTileKey&) const noexcept = default;
};

struct BandBMeshletTileKeyHash {
    [[nodiscard]] std::size_t operator()(const BandBMeshletTileKey& key) const noexcept {
        std::size_t seed = SurfaceChunkBoundsKeyHash{}(key.boundsKey);
        seed ^= static_cast<std::size_t>(key.coarseEdgesMask) + 0x9E3779B97F4A7C15ULL + (seed << 6U) + (seed >> 2U);
        return seed;
    }
};

// CPU-compiled Band B adaptive meshlet ready for GPU storage/index upload.
struct CompiledBandBMeshletTile {
    BandBMeshletTileKey key{};
    std::vector<BreaklineMeshletGpuVertex> vertices;
    std::vector<std::uint16_t> paddedIndices;
    std::uint32_t triangleIndexCount = 0U;
    engine::breaklineMeshlets::CompiledStratigraphicShellBlock stratigraphicShellBlock{};
    glm::vec3 minimumCurvedMeters{0.0f, 0.0f, 0.0f};
    glm::vec3 maximumCurvedMeters{0.0f, 0.0f, 0.0f};
    bool hasActiveShellBlock = false;
    bool eligibleForBandB = false;
    bool valid = false;
};

// Compiles one Band B static surface chunk into a watertight Garland & Heckbert QEM breakline-aligned adaptive meshlet
// sampling live SurfaceRelief overlays, outward perimeter sealing skirts, and planet-anchored stratigraphy.
[[nodiscard]] CompiledBandBMeshletTile buildBandBMeshletTile(const BandBMeshletTileKey& tileKey,
                                                             const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                             const engine::surfaceExplorer::SurfaceRelief& relief,
                                                             double planetRadiusMeters);

} // namespace derivean::render::world
