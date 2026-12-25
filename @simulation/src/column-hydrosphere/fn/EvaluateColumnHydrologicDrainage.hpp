#pragma once

#include "column-climate/schema/TwoDimensionalSurfaceWindField.hpp"
#include "column-hydrosphere/schema/ColumnHydrologicDrainageSnapshot.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnHydrosphere {

// Exact Budyko (1974) evaporative index E_actual / P_gross in [0, 1], with Zhang et al. (2004) forested watershed
// retention modulation (omega = 2.0 -> 2.84) when canopyCoverFraction > 0 and exact abiotic parity at 0.
[[nodiscard]] double evaluateBudykoEvaporativeIndex(double aridityIndex, double canopyCoverFraction = 0.0) noexcept;

// Evaluates a read-only, timestep-independent steady-state hydrologic climate, catchment drainage, closed-basin
// evaporite, and terrestrial cryosphere equilibrium snapshot from committed PlanetColumns state using a precomputed 2D
// planetary surface wind field (1T == NT bitwise identical).
[[nodiscard]] ColumnHydrologicDrainageSnapshot evaluateColumnHydrologicDrainage(
    const planetColumns::PlanetColumns& columns, const columnClimate::TwoDimensionalSurfaceWindField& surfaceWindField,
    core::WorkQueue* workQueue = nullptr);

// Convenience overload computing the 2D planetary surface wind field at elapsedSeconds before evaluating drainage.
[[nodiscard]] ColumnHydrologicDrainageSnapshot evaluateColumnHydrologicDrainage(
    const planetColumns::PlanetColumns& columns,
    double elapsedSeconds = static_cast<double>(chronology::planetGenerationEnd.epochSeconds),
    core::WorkQueue* workQueue = nullptr);

// Convenience overload defaulting elapsedSeconds to planetGenerationEnd.epochSeconds when supplying a WorkQueue.
[[nodiscard]] inline ColumnHydrologicDrainageSnapshot evaluateColumnHydrologicDrainage(
    const planetColumns::PlanetColumns& columns, core::WorkQueue* workQueue) {
    return evaluateColumnHydrologicDrainage(columns, static_cast<double>(chronology::planetGenerationEnd.epochSeconds),
                                            workQueue);
}

} // namespace derivean::simulation::columnHydrosphere
