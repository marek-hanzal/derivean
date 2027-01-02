// Parallel unified visco-plastic Aitken-accelerated Picard thin-viscous-sheet plate velocity solver: solves spherical
// plate balance (England & McKenzie 1982; Moresi & Solomatov 1998; Tackley 2000; Stadler et al. 2010; Mallard et al.
// 2016) with exact 4 * eta_eff * H_L Cauchy triangular lattice shear matching, pairwise antisymmetric Molnar-Lyon-Caen
// resistance on crustAndLidDeltaGpe, dry-vs-wet planetary hydration yield stiffening, normal-strain-weighted
// trench-safe Kaus (2010) stabilization, read-only mid-Picard live slab-pull coupling, exact NNR projection, and
// bitwise 1T == NT parity.
#pragma once

#include "column-tectonics/schema/PlateVelocitySolveOutput.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <span>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnTectonics {

// Solves the unified visco-plastic thin-viscous-sheet spherical plate balance (England & McKenzie 1982; Moresi &
// Solomatov 1998; Tackley 2000; Mallard et al. 2016) over warm-started Picard iterations using the matrix-free hybrid
// spherical multigrid + rigid-plate-preconditioned 2D-tangent PCG solver:
//   (eta_asth / H_asth) A_i v_i + sum_e (4 * eta_eff(eps_dot, D_e) * H_L * L_e / d_e) (v_i.t_ij + v_j.t_ji) t_ij
//       = (eta_asth / H_asth) A_i v_m,i + b_GPE,i + b_slab,i
// Strictly SPD on every Picard pass, rigid-rotation invariant on S^2, and bitwise 1T == NT deterministic.
void solveThinViscousSheetPlateVelocityInto(const planetColumns::PlanetColumns& columns,
                                            std::span<const core::Vector3Double> slabPullForcesNewtons,
                                            PlateVelocitySolveOutput& output, double durationSeconds = 0.0,
                                            core::WorkQueue* workQueue = nullptr, bool enableLiveSlabRefresh = false,
                                            std::span<const double> slabDragStiffnessNewtonsSecondsPerMeter = {},
                                            bool reusePreviousHierarchyTopology = false,
                                            double elapsedSeconds = chronology::planetGenerationEnd.epochSeconds);

[[nodiscard]] PlateVelocitySolveOutput solveThinViscousSheetPlateVelocity(
    const planetColumns::PlanetColumns& columns, std::span<const core::Vector3Double> slabPullForcesNewtons,
    double durationSeconds = 0.0, core::WorkQueue* workQueue = nullptr, bool enableLiveSlabRefresh = false,
    std::span<const double> slabDragStiffnessNewtonsSecondsPerMeter = {},
    double elapsedSeconds = chronology::planetGenerationEnd.epochSeconds);

} // namespace derivean::simulation::columnTectonics
