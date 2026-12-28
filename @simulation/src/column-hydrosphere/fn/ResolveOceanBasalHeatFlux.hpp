#pragma once

#include "column-climate/schema/StepClimateTransferCache.hpp"
#include "column-climate/schema/TwoDimensionalSurfaceWindField.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <span>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnHydrosphere::detail {

// Resolves per-column ocean basal heat flux [W/m^2] for sea-ice evaluation without copying the 328 KB cache vector.
// Writes directly into *oceanBasalHeatFluxCacheInOut when supplied, or a thread_local fallback buffer otherwise, and
// returns a non-owning span over the active basal heat flux array (empty when no sub-freezing ocean column exists).
[[nodiscard]] std::span<const double> resolveOceanBasalHeatFluxForSeaIce(
    planetColumns::PlanetColumns& columns, const columnClimate::TwoDimensionalSurfaceWindField& cachedSurfaceWindField,
    double midpointElapsedSeconds, bool applyClimateWeatherCycle, std::vector<double>* oceanBasalHeatFluxCacheInOut,
    columnClimate::StepClimateTransferCache* stepClimateCache, core::WorkQueue* workQueue);

} // namespace derivean::simulation::columnHydrosphere::detail
