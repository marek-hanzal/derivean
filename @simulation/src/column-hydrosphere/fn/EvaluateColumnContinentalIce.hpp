#pragma once

#include "column-hydrosphere/schema/ContinentalIceStepResult.hpp"
#include "column-hydrosphere/schema/HydrosphereErosionClimateContext.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnHydrosphere {

// Evolves mass-conserving grounded continental ice sheets on subaerial solid land columns (waterMassKilograms == 0)
// using Vialov (1958) / Cuffey & Paterson (2010) Shallow Ice Approximation equilibrium thickness and Jennings et al.
// (2018) / Hock (2003) snowfall-ablation balance:
// - Accumulation withdraws exact equal H2O mass from liquid oceans/condensate (real eustatic sea-level drop) and
//   releases local Feistel & Wagner (2006) fusion latent heat strictly into the accumulating column's crust.
// - Ablation returns exact meltwater mass to the hydrosphere (raising sea level) and absorbs local fusion latent heat
//   strictly from the melting column's crust.
// - Grounded ice mass is stored in surfaceIceMassKilograms on dry land columns (waterMassKilograms == 0), loading
//   Airy isostasy and elastic flexure (real Glacial Isostatic Adjustment and rebound on melt).
[[nodiscard]] ContinentalIceStepResult evaluateColumnContinentalIceSheets(
    planetColumns::PlanetColumns& columns, const HydrosphereErosionClimateContext& climateContext,
    double durationSeconds, core::WorkQueue* workQueue = nullptr,
    std::vector<double>* returnedMeltwaterPerColumnOut = nullptr);

} // namespace derivean::simulation::columnHydrosphere
