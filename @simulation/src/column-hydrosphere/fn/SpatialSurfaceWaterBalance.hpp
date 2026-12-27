#pragma once

#include "planet-columns/schema/PlanetColumns.hpp"

#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnHydrosphere {

// Deterministic compensated sums of authoritative per-column ocean/lake water, surface ice (floating sea ice +
// grounded continental ice sheets), grounded continental ice, and total surface H2O mass [kg] (1T == NT bitwise).
[[nodiscard]] double sumSpatialSurfaceWaterMassKilograms(const planetColumns::PlanetColumns& columns) noexcept;
[[nodiscard]] double sumSpatialSurfaceWaterMassKilograms(const planetColumns::PlanetColumns& columns,
                                                         core::WorkQueue* workQueue);
[[nodiscard]] double sumSpatialSurfaceIceMassKilograms(const planetColumns::PlanetColumns& columns) noexcept;
[[nodiscard]] double sumSpatialSurfaceIceMassKilograms(const planetColumns::PlanetColumns& columns,
                                                       core::WorkQueue* workQueue);
[[nodiscard]] double sumSpatialContinentalIceMassKilograms(const planetColumns::PlanetColumns& columns,
                                                           core::WorkQueue* workQueue = nullptr);
[[nodiscard]] double sumTotalSpatialSurfaceWaterEquivalentMassKilograms(const planetColumns::PlanetColumns& columns,
                                                                        core::WorkQueue* workQueue = nullptr);

// Builds exact basin-routing bedrock elevations (removing local Airy water-load depression when
// applyCoupledWaterLoadIsostasy is true, and adding Archimedes flotation draft on grounded continental ice sheets so
// oceans only float grounded ice above its grounding line). Bitwise 1T == NT deterministic.
void buildBasinRoutingBedrockElevations(const planetColumns::PlanetColumns& columns,
                                        std::vector<double>& routingBedrockElevationsOut,
                                        bool applyCoupledWaterLoadIsostasy, core::WorkQueue* workQueue = nullptr);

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

// Conservatively withdraws up to requestedMassKilograms from wet columns (waterMassKilograms > 0) weighted by local
// Clausius-Clapeyron evaporation potential area * e_sat(T_i), falling back to grounded continental ice sheets only if
// liquid ocean/lake water is exhausted. Optionally records exact per-column withdrawn H2O and lost ice mass [kg].
double withdrawSpatialSurfaceWaterMassKilograms(planetColumns::PlanetColumns& columns, double requestedMassKilograms,
                                                core::WorkQueue* workQueue = nullptr,
                                                std::vector<double>* withdrawnMassPerColumnOut = nullptr,
                                                std::vector<double>* lostIceMassPerColumnOut = nullptr);

} // namespace derivean::simulation::columnHydrosphere
