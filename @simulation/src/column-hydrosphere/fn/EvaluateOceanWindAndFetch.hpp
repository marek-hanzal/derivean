#pragma once

#include "column-hydrosphere/schema/ColumnOceanWindWaveState.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "work-queue/service/WorkQueue.hpp"

namespace derivean::simulation::columnHydrosphere {

// Evaluates deterministic per-column planetary surface wind, upwind Voronoi ocean fetch (stopping at dry coastlines
// and consolidated pack ice >= 85% cover), and JONSWAP / Pierson-Moskowitz sea-state fields (1T == NT bit-identical).
[[nodiscard]] PlanetaryOceanWindWaveField evaluatePlanetaryOceanWindAndFetch(
    const planetColumns::PlanetColumns& columns, double elapsedSeconds, core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::columnHydrosphere
