#pragma once

#include "column-hydrosphere/schema/ColumnHydrologicDrainageSnapshot.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <cstdint>
#include <span>

namespace derivean::simulation::columnHydrosphere::detail {

// Builds the lower-star DepressionMergeTree over bedrock elevationMeters, accumulates catchment area and steady-state
// subaerial runoff discharge down steepest-descent receivers, routes overflowing closed-basin discharge across exact
// merge-tree spill saddles into lower receiving basins/oceans, computes downhill unit tangent vectors, and evaluates
// continuous closed-basin evaporite potential.
void routeSteadyStateCatchmentDrainage(const planetColumns::PlanetColumns& columns,
                                       std::span<const std::uint8_t> subBoilingMask,
                                       std::span<const double> grossPrecipitationMetersPerSecond,
                                       std::span<const double> potentialEvaporationMetersPerSecond,
                                       std::span<const double> netRunoffSurplusMetersPerSecond,
                                       std::span<const double> budykoAridityIndex, bool hasActiveHydrology,
                                       ColumnHydrologicDrainageSnapshot& snapshotInOut);

} // namespace derivean::simulation::columnHydrosphere::detail
