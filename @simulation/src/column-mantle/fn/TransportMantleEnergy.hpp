#pragma once

#include "column-mantle/fn/EvolveColumnMantle.hpp"
#include "column-mantle/schema/MantleTransportWorkspace.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <span>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnMantle {

// Strictly conservative parallel upper-mantle thermal energy transport (bitwise 1T == NT deterministic via
// edge-compute + fixed-slot cell-gather):
// 1. Pairwise antisymmetric finite-volume upwind advection with Hager & O'Connell (1981) Couette plate entrainment
//    (v_m + 0.35*v_plate) and incompressible 2-layer Boussinesq lower-mantle return balance (strict maximum principle
//    and machine-precision zero global drift without global temperature corrections).
// 2. Local zero-mean vertical overturning source: CMB plumes (Dalton et al. 2014), internally-heated downwelling &
//    subducted slab cooling (active even when CMB superadiabatic jump == 0), Wilson-cycle continental blanketing
//    (Gurnis 1988; Coltice et al. 2007), and passive ambient mid-ocean ridge upwelling (zero artificial plume heating).
// 3. Conservative mass-weighted implicit lateral eddy diffusion solved via ScreenedHelmholtzSolver and committed via
//    exact pairwise antisymmetric edge energy fluxes so sum(E_mantle) is conserved to ~1e-16 without global rebalance.
void transportMantleThermalEnergy(planetColumns::PlanetColumns& columns,
                                  std::span<const core::Vector3Double> mantleVelocityVectors, double mantleDepthMeters,
                                  double convectionDepthMeters, double stokesVelocityFactor, double durationSeconds,
                                  ColumnMantleStepSummary& summary, core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::columnMantle
