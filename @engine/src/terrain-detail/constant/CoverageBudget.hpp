#pragma once
#include <cstddef>

namespace derivean::engine::terrainDetail {
// The largest desktop inventory starts with 3,200 volumes. Reserve room for subdivision,
// disconnected bodies and partial contact fragmentation. Never publish a truncated boundary.
inline constexpr std::size_t maximumSourcePoints = 16384;
inline constexpr std::size_t maximumBoundaryTriangles = 262144;
} // namespace derivean::engine::terrainDetail
