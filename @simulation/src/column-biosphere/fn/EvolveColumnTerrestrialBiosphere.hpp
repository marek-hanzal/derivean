#pragma once

#include "column-biosphere/schema/ColumnBiosphereStepResult.hpp"
#include "column-hydrosphere/schema/HydrosphereErosionClimateContext.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnBiosphere::detail {

struct TerrestrialBiosphereClimateView {
    const columnHydrosphere::HydrosphereErosionClimateContext* context = nullptr;
};

struct TerrestrialBurialCapacitySample {
    double baseBurialRateCarbonKilogramsPerYear = 0.0;
    double weightedMeanAridityIndex = 1.0;
};

struct TerrestrialEvolutionOutput {
    double finalSpatialVegetationCarbonMassKilograms = 0.0;
    double meanLandSoilThicknessMeters = 0.0;
    double meanLandBiomassCarbonDensityKilogramsPerSquareMeter = 0.0;
    double vegetatedLandFraction = 0.0;
};

// Deterministically evaluates pre-step terrestrial organic carbon burial capacity (without O2 wildfire gate) from
// committed vegetation canopy cover and hydrologic climate forcing with exact 1T == NT parity.
[[nodiscard]] TerrestrialBurialCapacitySample sampleTerrestrialOrganicBurialCapacity(
    const planetColumns::PlanetColumns& columns, const columnHydrosphere::HydrosphereErosionClimateContext* climate,
    core::WorkQueue* workQueue);

// Advances per-column Heimsath (1997) pedogenic soil and continuous terrestrial flora biomass ODE with exact
// stoichiometric CO2/O2 closure (never underflowing CO2 or O2; < 1e-15 elemental C and redox O2 drift) and exact
// 1T == NT bitwise parity.
[[nodiscard]] TerrestrialEvolutionOutput evolveColumnTerrestrialSoilAndFlora(
    planetColumns::PlanetColumns& columns, const columnHydrosphere::HydrosphereErosionClimateContext* climate,
    double durationYears, core::WorkQueue* workQueue);

} // namespace derivean::simulation::columnBiosphere::detail
