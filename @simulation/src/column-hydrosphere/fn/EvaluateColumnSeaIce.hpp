#pragma once

#include "column-hydrosphere/schema/ColumnSeaIceEvaluationResult.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <span>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnHydrosphere {

// Evaluates authoritative per-column sea-ice mass and areal cover strictly on wet sub-freezing columns
// (waterMassKilograms > 0, T < 273.15 K, non-molten) using Maykut & Untersteiner (1971) conductive equilibrium
// thickness bounded by local water inventory, and conservatively exchanges exact Feistel & Wagner (2006) fusion latent
// heat (L_f = 333.55 kJ/kg) between crustInternalEnergyJoules and atmosphere.volatileAndAtmosphereInternalEnergyJoules.
// Optional oceanBasalHeatFluxWattsPerSquareMeter overrides the uniform 10 W/m^2 polar ocean basal heat flux per column
// from coupled ocean circulation convergence. Dry columns remain exact 0.0 kg ice and 0.0 ice fraction.
[[nodiscard]] ColumnSeaIceEvaluationResult evaluateColumnSeaIce(
    planetColumns::PlanetColumns& columns, double previousTotalSurfaceIceMassKilograms,
    core::WorkQueue* workQueue = nullptr, std::span<const double> oceanBasalHeatFluxWattsPerSquareMeter = {});

} // namespace derivean::simulation::columnHydrosphere
