#pragma once

#include "hydrostatics/schema/HydrostaticMassCount.hpp"
#include "hydrostatics/schema/HydrostaticProfile.hpp"
#include "world-grid/schema/WorldGrid.hpp"
#include "world-magma/schema/MagmaInventory.hpp"
#include "world-material/schema/MaterialBlock.hpp"

#include <optional>
#include <span>

namespace derivean::simulation::planet {

// Each mass reducer receives every complete plane exactly once, in any order.
[[nodiscard]] bool addHydrostaticPlane(const world::WorldGrid& grid, std::uint32_t block, std::uint32_t plane,
                                       const world::MaterialBlock& owners, std::span<HydrostaticMassCount> masses);
// Only material extracted from the lower stock crosses the reference boundary.
// Deliveries and available outlets are already included in this amount.
[[nodiscard]] std::optional<world::QuantityCount> extractedMagmaMassCounts(const world::WorldGrid& grid,
                                                                           const world::MagmaInventory& magma);
[[nodiscard]] std::optional<HydrostaticProfile> integrateHydrostaticShells(const world::WorldGrid& grid,
                                                                           std::span<const HydrostaticMassCount> masses,
                                                                           world::QuantityCount extracted);

} // namespace derivean::simulation::planet
