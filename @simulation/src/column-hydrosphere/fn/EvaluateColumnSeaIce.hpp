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
// When durationSeconds > 0.0, per-column freeze/melt mass and cover transitions are bounded physically by finite-time
// Stefan (1891) / Maykut (1978) conductive and air-sea heat transfer rates (converging identically to equilibrium on
// deep-time intervals); durationSeconds <= 0.0 solves instantaneous steady-state equilibrium directly.
[[nodiscard]] ColumnSeaIceEvaluationResult evaluateColumnSeaIce(
    planetColumns::PlanetColumns& columns, double previousTotalSurfaceIceMassKilograms,
    core::WorkQueue* workQueue = nullptr, std::span<const double> oceanBasalHeatFluxWattsPerSquareMeter = {},
    double durationSeconds = -1.0);

} // namespace derivean::simulation::columnHydrosphere
