#pragma once
#include "material-geometry/schema/MaterialVolume.hpp"
#include <span>

namespace derivean::world::moving {
// Requires disjoint initial interiors and proven orientation of every tetrahedron for the entire drift.
[[nodiscard]] bool radialSeparation(std::span<const MaterialVolume> start, std::span<const MaterialVolume> end);
} // namespace derivean::world::moving
