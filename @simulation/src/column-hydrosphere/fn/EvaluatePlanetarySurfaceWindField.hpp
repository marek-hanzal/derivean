#pragma once

#include "column-climate/schema/TwoDimensionalSurfaceWindField.hpp"
#include "column-hydrosphere/fn/EvaluatePlanetaryOceanSurfaceWind.hpp"
#include "column-hydrosphere/schema/PlanetarySurfaceWindField.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnHydrosphere {

// Projects a precomputed 2D planetary surface wind field into per-column float32 surface wind arrays (east, north,
// speed) on both land and ocean columns (1T == NT bitwise identical).
[[nodiscard]] PlanetarySurfaceWindField evaluatePlanetarySurfaceWindField(
    const planetColumns::PlanetColumns& columns, const columnClimate::TwoDimensionalSurfaceWindField& surfaceWindField,
    core::WorkQueue* workQueue = nullptr);

// Convenience overload computing the 2D planetary surface wind field at elapsedSeconds before projecting to float32.
[[nodiscard]] PlanetarySurfaceWindField evaluatePlanetarySurfaceWindField(
    const planetColumns::PlanetColumns& columns,
    double elapsedSeconds = static_cast<double>(chronology::planetGenerationEnd.epochSeconds),
    core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::columnHydrosphere
