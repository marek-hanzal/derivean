#pragma once

#include "column-climate/constant/ColumnClimateConstants.hpp"
#include "column-climate/schema/PlanetaryOceanCirculationField.hpp"
#include "column-climate/schema/TwoDimensionalSurfaceWindField.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnClimate {

// Evaluates steady-state spherical Stommel (1948) barotropic ocean gyres, exact divergence-free triangle-averaged edge
// volume fluxes (strictly zero across coastlines), Voronoi flux-moment upper-ocean velocities, and exact zero-sum
// Ekman (1905) coastal/equatorial upwelling using a precomputed 2D planetary surface wind field (bitwise 1T == NT).
[[nodiscard]] PlanetaryOceanCirculationField evaluatePlanetaryOceanCirculation(
    const planetColumns::PlanetColumns& columns, const TwoDimensionalSurfaceWindField& surfaceWindField,
    core::WorkQueue* workQueue = nullptr,
    double planetaryRotationRateRadiansPerSecond = referenceEarthRotationRateRadiansPerSecond);

// Convenience overload computing the 2D planetary surface wind field before solving ocean circulation.
[[nodiscard]] PlanetaryOceanCirculationField evaluatePlanetaryOceanCirculation(
    const planetColumns::PlanetColumns& columns,
    double elapsedSeconds = static_cast<double>(chronology::planetGenerationEnd.epochSeconds),
    core::WorkQueue* workQueue = nullptr,
    double planetaryRotationRateRadiansPerSecond = referenceEarthRotationRateRadiansPerSecond);

} // namespace derivean::simulation::columnClimate
