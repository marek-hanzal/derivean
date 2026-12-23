#pragma once

#include "planet-columns/schema/PlanetColumns.hpp"

#include <cstdint>
#include <span>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnHydrosphere::detail {

// Distributes totalPrecipitableWaterMassKilograms across cool sub-boiling columns using finite-length L_moist = 2,500
// km horizontal moisture transport (Trenberth 1998), Hadley/Ferrel/Polar convergence belts (Held & Soden 2006), zonal
// trade/westerly orographic uplift & rain shadow (Roe 2005), and dimensionless Budyko P_gross - E_pot aridity closure
// so arid subtropical and rain-shadow basins remain dry while conserving 100% of H2O mass.
void distributeAtmosphericPrecipitationMass(
    const planetColumns::PlanetColumns& columns, std::span<const double> unloadedBedrockElevationMeters,
    std::span<const std::uint8_t> subBoilingMask, std::span<const double> evaporativeFluxKilogramsPerSquareMeter,
    std::span<const double> potentialEvaporationMetersPerSecond, double meanPotentialEvaporationMetersPerSecond,
    double totalSubBoilingArea, double totalEvaporatedMassKilograms, double globalCondensateMassKilograms,
    double totalPrecipitableWaterMassKilograms, std::vector<double>& routedColumnWaterMassInOut,
    core::WorkQueue* workQueue);

} // namespace derivean::simulation::columnHydrosphere::detail
