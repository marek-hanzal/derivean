#pragma once

#include "column-climate/constant/ColumnClimateConstants.hpp"
#include "column-climate/schema/TwoDimensionalSurfaceWindField.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnClimate {

// Evaluates the dimensionless 3-cell Hadley/Ferrel/Polar base surface wind factors (east, north) at sin(latitude).
void evaluateThreeCellBaseWindFactors(double sineLatitude, double& eastFactorOut, double& northFactorOut) noexcept;

// Evaluates the 2D planetary 10 m surface wind field on all land and ocean columns:
//   1. 3-cell Hadley/Ferrel/Polar zonal/meridional base scaled by Lorenz (1967) heat-engine dissipation and
//      Large & Pond (1981) open-ocean drag.
//   2. Regional land-sea thermal anomaly T' = T_s - T_zonal(lat) smoothed over 1,800 km via screened-Helmholtz solve
//      and converted via exact local 2x2 Matsuno-Gill Ekman-geostrophic balance r_f u' + f (n x u') = alpha_p grad T*.
//   3. Cross-ridge mechanical orographic blocking over subaerial relief while preserving along-barrier steering.
//   4. Optional closed-form divergence-free atmospheric streamfunction psi_atm and exact triangle-averaged edge volume
//      fluxes Q_atm (sum s_{i,e} Q_atm[e] == 0 to machine precision).
// Bitwise 1T == NT deterministic; strictly zero in vacuum.
// Allocation-reusing overload populating fieldOut in place while retaining existing vector capacities.
void evaluateTwoDimensionalSurfaceWindInto(
    const planetColumns::PlanetColumns& columns, TwoDimensionalSurfaceWindField& fieldOut,
    double elapsedSeconds = static_cast<double>(chronology::planetGenerationEnd.epochSeconds),
    core::WorkQueue* workQueue = nullptr, bool computeAtmosphericStreamfunction = true,
    double planetaryRotationRateRadiansPerSecond = referenceEarthRotationRateRadiansPerSecond);

[[nodiscard]] TwoDimensionalSurfaceWindField evaluateTwoDimensionalSurfaceWind(
    const planetColumns::PlanetColumns& columns,
    double elapsedSeconds = static_cast<double>(chronology::planetGenerationEnd.epochSeconds),
    core::WorkQueue* workQueue = nullptr, bool computeAtmosphericStreamfunction = true,
    double planetaryRotationRateRadiansPerSecond = referenceEarthRotationRateRadiansPerSecond);

} // namespace derivean::simulation::columnClimate
