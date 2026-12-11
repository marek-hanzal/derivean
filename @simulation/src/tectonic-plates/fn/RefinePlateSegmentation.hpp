#pragma once

#include "sphere/schema/VoronoiSphereGrid.hpp"
#include "tectonic-plates/schema/TectonicPlatePlanetState.hpp"

#include <cstdint>
#include <vector>

namespace derivean::simulation::tectonicPlates {

void smoothSingleCellPeninsulas(const sphere::VoronoiSphereGrid& grid, std::vector<std::uint32_t>& cellComponents);

[[nodiscard]] std::uint32_t mergeSmallPlateComponents(const sphere::VoronoiSphereGrid& grid,
                                                      const TectonicPlatePlanetState& plateState,
                                                      std::vector<std::uint32_t>& cellComponents,
                                                      std::uint32_t componentCount);

} // namespace derivean::simulation::tectonicPlates
