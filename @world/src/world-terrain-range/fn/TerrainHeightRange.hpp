#pragma once

#include "world-terrain-range/schema/TerrainHeightRange.hpp"
#include "world-vector/schema/Vector3Double.hpp"

#include <array>
#include <cstdint>
#include <optional>

namespace derivean::world {

struct Terrain;

// Bound all radial surface heights in the spherical convex hull of four unit directions.
// Success guarantees a single patch free of rifts and lava lobes. Otherwise sample terrainColumn directly.
// Also return the common corner cell for per-cell attributes, or surfaceCellCount(width)
// when the corners disagree. This avoids a second projection even on a possible rift.
[[nodiscard]] std::optional<TerrainHeightRange> terrainHeightRange(const Terrain& terrain,
                                                                   const std::array<Vector3Double, 4>& corners,
                                                                   std::uint32_t& commonCell) noexcept;

} // namespace derivean::world
