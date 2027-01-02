#pragma once

#include <compare>
#include <cstdint>

namespace derivean::engine::planetPersistence {

// Deterministic spatial address for a local surface chunk attached to a Voronoi planetary column.
struct SurfaceChunkKey {
    std::uint32_t hostColumnIndex = 0U;
    std::int32_t chunkCoordinateEast = 0;
    std::int32_t chunkCoordinateNorth = 0;
    std::uint32_t levelOfDetail = 0U;

    auto operator<=>(const SurfaceChunkKey&) const = default;
};

} // namespace derivean::engine::planetPersistence
