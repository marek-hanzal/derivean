// Parallel 4-pass fused CFL-substepped crustal transport: precomputes constant-velocity compact edge transport tables
// once per step, fuses MUSCL TVD gradients + lower-crustal spreading + advection raw edge transfers, evaluates
// canonical antisymmetric edge transfers, 2nd-order TVD advected brittle damage & fractal lithosphere fabric with local
// discrete maximum principle, McKenzie (1978) divergent lithospheric thinning, and sparse crustal differentiation with
// exact conservation and bitwise 1T == NT parity.
#pragma once

#include "column-tectonics/fn/DifferentiateCrustalColumns.hpp"
#include "column-tectonics/schema/CellTransferSnapshot.hpp"
#include "column-tectonics/schema/ColumnSurfaceResurfacingOutput.hpp"
#include "column-tectonics/schema/ColumnTectonicsResult.hpp"
#include "column-tectonics/schema/CrustalAdvectionWorkspace.hpp"
#include "column-tectonics/schema/EdgeRawTransferPacket.hpp"
#include "column-tectonics/schema/PreparedAdvectionEdge.hpp"
#include "column-tectonics/schema/PreparedCommitEdge.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <cstdint>
#include <span>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnTectonics {

// Parallel strictly conservative CFL-substepped second-order unstructured TVD MUSCL (Darwish & Moukalled 2003; van Leer
// 1977 MC / Roe 1986 Superbee) finite-volume crustal transport, Bird (1991) lower-crustal felsic spreading, and sparse
// per-substep ridge/subduction differentiation. Bitwise 1T == NT identical with exact mass/energy conservation.
void advectAndDifferentiateCrustalColumnsWithWorkspace(
    planetColumns::PlanetColumns& columns, std::span<const double> edgeNormalVelocityMetersPerSecond,
    double durationSeconds, std::uint32_t substepCount, ColumnTectonicsStepSummary& summary,
    CrustalAdvectionWorkspace& workspace, core::WorkQueue* workQueue = nullptr,
    std::span<const double> edgeRiftOpeningFactor = {}, ColumnSurfaceResurfacingOutput* surfaceResurfacingOut = nullptr,
    double elapsedSeconds = chronology::planetGenerationEnd.epochSeconds,
    std::span<const double> edgeConvergenceMetersPerSecond = {}, std::span<const double> edgeYieldFraction = {});

void advectAndDifferentiateCrustalColumns(planetColumns::PlanetColumns& columns,
                                          std::span<const double> edgeNormalVelocityMetersPerSecond,
                                          double durationSeconds, std::uint32_t substepCount,
                                          ColumnTectonicsStepSummary& summary, core::WorkQueue* workQueue = nullptr,
                                          std::span<const double> edgeRiftOpeningFactor = {},
                                          ColumnSurfaceResurfacingOutput* surfaceResurfacingOut = nullptr,
                                          double elapsedSeconds = chronology::planetGenerationEnd.epochSeconds,
                                          std::span<const double> edgeConvergenceMetersPerSecond = {},
                                          std::span<const double> edgeYieldFraction = {});

} // namespace derivean::simulation::columnTectonics
