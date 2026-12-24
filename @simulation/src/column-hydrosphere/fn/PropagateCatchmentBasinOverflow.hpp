#pragma once

#include "column-hydrosphere/schema/DepressionMergeTree.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::columnHydrosphere::detail {

// Routes steady-state runoff discharge and catchment area out of overflowing closed depressions across exact
// DepressionMergeTree spill saddles whenever basin inflow exceeds the basin's subaerial evaporative deficit
// sum(a_j * max(0, E_pot_j - P_gross_j)). Preserves exact downslope inequalities and terminal sink conservation.
void propagateCatchmentBasinOverflow(const planetColumns::PlanetColumns& columns, const DepressionMergeTree& mergeTree,
                                     std::span<const std::uint8_t> subBoilingMask,
                                     std::span<const std::uint8_t> isStandingWater,
                                     std::span<const double> grossPrecipitationMetersPerSecond,
                                     std::span<const double> potentialEvaporationMetersPerSecond,
                                     std::vector<double>& catchmentAreaInOut, std::vector<double>& runoffDischargeInOut,
                                     std::vector<std::uint32_t>& activeOwnerOut,
                                     std::vector<std::uint8_t>& nodeOverflowedOut,
                                     std::vector<std::uint8_t>& pitSpilledOut);

} // namespace derivean::simulation::columnHydrosphere::detail
