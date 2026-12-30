#pragma once

#include "procedural-rock-mesh/schema/ProceduralRockMesh.hpp"

#include <cstdint>

namespace derivean::engine::proceduralRockMesh {

// Builds a closed faceted convex rock boulder mesh by intersecting seeded cleavage half-spaces (no grid
// discretization), centered at the volume centroid and normalized to unit equivalent spherical diameter.
[[nodiscard]] ProceduralRockMesh buildProceduralRockBoulderMesh(std::uint32_t archetypeSeed);

} // namespace derivean::engine::proceduralRockMesh
