#pragma once
#include "refinement-flux/schema/FluxEnclosure.hpp"
#include <array>
#include <cstddef>

namespace derivean::simulation::transfer::detail {
// Integral of reciprocal density on the unit 5-simplex, with four tetrahedron density
// values and an extra copy of each vertex appearing in the quadratic numerator.
[[nodiscard]] FluxEnclosure encloseReciprocalDensity(const std::array<world::ExactMaterialFieldNumber, 4>& densities,
                                                     std::size_t first, std::size_t second, unsigned precisionBits);
} // namespace derivean::simulation::transfer::detail
