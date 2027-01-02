#pragma once

#include "column-climate/schema/TwoDimensionalSurfaceWindField.hpp"
#include "column-hydrosphere/schema/ColumnOceanWindWaveState.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnHydrosphere {

// Evaluates deterministic per-column upwind Voronoi ocean fetch (stopping at dry coastlines and consolidated pack ice
// >= 85% cover) and JONSWAP / Pierson-Moskowitz sea-state fields from a precomputed 2D planetary surface wind field
// (1T == NT bit-identical).
[[nodiscard]] PlanetaryOceanWindWaveField evaluatePlanetaryOceanWindAndFetch(
    const planetColumns::PlanetColumns& columns, const columnClimate::TwoDimensionalSurfaceWindField& surfaceWindField,
    core::WorkQueue* workQueue = nullptr);

// Convenience overload computing the 2D planetary surface wind field at elapsedSeconds before evaluating ocean waves.
[[nodiscard]] PlanetaryOceanWindWaveField evaluatePlanetaryOceanWindAndFetch(
    const planetColumns::PlanetColumns& columns, double elapsedSeconds, core::WorkQueue* workQueue = nullptr);

// Evaluates 48-step upwind Voronoi fetch across all open water and JONSWAP / Pierson-Moskowitz sea state strictly on
// coastal open-water cells adjacent to dry land using a precomputed 2D planetary surface wind field.
[[nodiscard]] PlanetaryOceanWindWaveField evaluateCoastalOceanWindAndFetch(
    const planetColumns::PlanetColumns& columns, const columnClimate::TwoDimensionalSurfaceWindField& surfaceWindField,
    core::WorkQueue* workQueue = nullptr);

// Convenience overload computing the 2D planetary surface wind field at elapsedSeconds before evaluating coastal waves.
[[nodiscard]] PlanetaryOceanWindWaveField evaluateCoastalOceanWindAndFetch(const planetColumns::PlanetColumns& columns,
                                                                           double elapsedSeconds,
                                                                           core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::columnHydrosphere
