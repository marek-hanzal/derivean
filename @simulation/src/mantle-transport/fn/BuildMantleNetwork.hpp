#pragma once

#include "mantle-transport/schema/MantleNetwork.hpp"
#include "world-grid/schema/WorldGrid.hpp"

namespace derivean::simulation::planet {
struct HydrostaticProfile;

[[nodiscard]] std::shared_ptr<const MantleNetwork> buildMantleNetwork(const world::WorldGrid& grid,
                                                                      const HydrostaticProfile& profile);
} // namespace derivean::simulation::planet
