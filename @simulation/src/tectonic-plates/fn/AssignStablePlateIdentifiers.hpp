#pragma once

#include "sphere/schema/VoronoiSphereGrid.hpp"
#include "tectonic-plates/schema/TectonicPlatePlanetState.hpp"

#include <cstdint>
#include <vector>

namespace derivean::simulation::tectonicPlates {

void assignStagnantLidIdentifier(const sphere::VoronoiSphereGrid& grid,
                                 const std::vector<std::uint32_t>& previousIdentifiers,
                                 TectonicPlatePlanetState& plateState);

void assignStablePlateIdentifiers(const sphere::VoronoiSphereGrid& grid,
                                  const std::vector<std::uint32_t>& previousIdentifiers,
                                  const std::vector<std::uint32_t>& cellComponents, std::uint32_t componentCount,
                                  TectonicPlatePlanetState& plateState);

} // namespace derivean::simulation::tectonicPlates
