#pragma once

#include "column-hydrosphere/fn/EvaluatePlanetaryOceanSurfaceWind.hpp"
#include "column-hydrosphere/schema/PlanetarySurfaceWindField.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnHydrosphere {

// Evaluates deterministic all-column 10 m surface wind components [m/s] (east, north, speed) on both land and ocean
// columns using the shared Hadley/Ferrel/Polar circulation belts and baroclinic thermal-wind equation (1T == NT
// bitwise identical; strictly zero when surfacePressurePascals <= 0 or atmosphere is disabled).
[[nodiscard]] PlanetarySurfaceWindField evaluatePlanetarySurfaceWindField(
    const planetColumns::PlanetColumns& columns,
    double elapsedSeconds = static_cast<double>(chronology::planetGenerationEnd.epochSeconds),
    core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::columnHydrosphere
