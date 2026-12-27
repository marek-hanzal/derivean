#pragma once

#include "planet-columns/schema/PlanetColumns.hpp"

#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnHydrosphere {

// Deterministic compensated sums of authoritative per-column surface water and sea-ice mass [kg] (1T == NT bitwise).
[[nodiscard]] double sumSpatialSurfaceWaterMassKilograms(const planetColumns::PlanetColumns& columns) noexcept;
[[nodiscard]] double sumSpatialSurfaceWaterMassKilograms(const planetColumns::PlanetColumns& columns,
                                                         core::WorkQueue* workQueue);
[[nodiscard]] double sumSpatialSurfaceIceMassKilograms(const planetColumns::PlanetColumns& columns) noexcept;
[[nodiscard]] double sumSpatialSurfaceIceMassKilograms(const planetColumns::PlanetColumns& columns,
                                                       core::WorkQueue* workQueue);

// Reconstructs exact unloaded bedrock elevation z_i^0 = elevationMeters[i] + (rho_w / rho_m) * d_i^old across all
// columns while preserving active flexuralDeflectionMeters identically (1T == NT deterministic).
void reconstructUnloadedBedrockElevations(const planetColumns::PlanetColumns& columns,
                                          std::vector<double>& unloadedBedrockElevationsOut,
                                          core::WorkQueue* workQueue = nullptr);

// Exact H2O boiling / sublimation phase-boundary temperature [K] at atmospheric surfacePressurePascals, obtained by
// inverting Wagner & Pruss (2002) IAPWS-95 / Murphy & Koop (2005) saturation vapor pressure via bracketed bisection.
// Clamps cleanly at the 647.096 K critical temperature above 22.064 MPa (no liquid phase exists in supercritical
// steam).
[[nodiscard]] double computeWaterBoilingPointKelvin(double surfacePressurePascals) noexcept;

// Conservatively withdraws up to requestedMassKilograms strictly from wet columns (waterMassKilograms > 0), weighted
// by local Clausius-Clapeyron evaporation potential area * e_sat(T_i) with exact water-filling capping so dry columns
// remain exact 0.0 kg, surfaceIceMassKilograms stays <= waterMassKilograms, and total removed mass matches the
// returned scalar to float64 precision.
double withdrawSpatialSurfaceWaterMassKilograms(planetColumns::PlanetColumns& columns, double requestedMassKilograms,
                                                core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::columnHydrosphere
