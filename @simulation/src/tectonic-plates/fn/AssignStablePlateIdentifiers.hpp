#pragma once

#include "sphere/schema/VoronoiSphereGrid.hpp"
#include "tectonic-plates/schema/TectonicPlatePlanetState.hpp"

#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::tectonicPlates {

// Assign each unassigned locally solid cell (cellIsSolid[i] != 0) to a connected-component index starting at
// initialComponentCount, leaving molten cells (cellIsSolid[i] == 0) at unassignedComponentIndex.
[[nodiscard]] std::uint32_t appendConnectedSolidComponents(const sphere::VoronoiSphereGrid& grid,
                                                           std::span<const std::uint8_t> cellIsSolid,
                                                           std::uint32_t unassignedComponentIndex,
                                                           std::uint32_t initialComponentCount,
                                                           std::vector<std::uint32_t>& cellComponents);

void assignConnectedSolidComponentIdentifiers(const sphere::VoronoiSphereGrid& grid,
                                              std::span<const std::uint8_t> cellIsSolid,
                                              const std::vector<std::uint32_t>& previousIdentifiers,
                                              TectonicPlatePlanetState& plateState);

void assignStablePlateIdentifiers(const sphere::VoronoiSphereGrid& grid,
                                  const std::vector<std::uint32_t>& previousIdentifiers,
                                  const std::vector<std::uint32_t>& cellComponents, std::uint32_t componentCount,
                                  TectonicPlatePlanetState& plateState);

} // namespace derivean::simulation::tectonicPlates
