#pragma once

#include "sphere/schema/VoronoiSphereGrid.hpp"
#include "tectonic-plates/schema/TectonicPlatePlanetState.hpp"

#include <cstddef>
#include <cstdint>
#include <unordered_map>

namespace derivean::simulation::tectonicPlates {

// Projects solved plate Euler poles onto the exact global no-net-rotation (NNR) reference frame
// (Argus, Gordon & DeMets 2011), applies the uniform global speed sanity cap preserving exact NNR,
// evaluates tangent rigid-body cell velocities, and records the residual spin norm.
void projectPlatesOntoNoNetRotationFrame(const sphere::VoronoiSphereGrid& grid,
                                         const std::unordered_map<std::uint32_t, std::size_t>& plateSlotByIdentifier,
                                         TectonicPlatePlanetState& plateState);

} // namespace derivean::simulation::tectonicPlates
