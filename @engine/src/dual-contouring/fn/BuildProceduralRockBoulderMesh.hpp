#pragma once

#include "dual-contouring/schema/DualContouringMesh.hpp"

#include <cstdint>

namespace derivean::engine::dualContouring {

// Deterministically generate a closed, faceted three-dimensional rock boulder mesh by intersecting seeded cleavage
// half-spaces on an anisotropic triaxial hull, centered at the origin and normalized to unit equivalent diameter
// (Ju et al. 2002).
[[nodiscard]] DualContouringMesh buildProceduralRockBoulderMesh(std::uint32_t archetypeSeed,
                                                                std::uint32_t gridResolution = 10U);

} // namespace derivean::engine::dualContouring
