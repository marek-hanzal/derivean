#pragma once

#include "column-tectonics/schema/ColumnSurfaceResurfacingOutput.hpp"
#include "column-tectonics/schema/ColumnTectonicsResult.hpp"
#include "column-tectonics/schema/ColumnTectonicsStepScratch.hpp"
#include "column-tectonics/schema/PlateVelocitySolveOutput.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-columns/fn/CompactColumnGridGeometry.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <cstddef>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnTectonics::detail {

// Evaluates the exact maximum per-cell advective area flux rate [1/s] from the committed plate velocity field.
[[nodiscard]] double computeCommittedPlateMaximumCellFluxRatePerSecond(
    const planetColumns::PlanetColumns& columns,
    const planetColumns::CompactColumnGridGeometry& compactGeometry) noexcept;

// Evaluates deterministic edge normal velocities, rift opening factors, plastic strain rates, and CFL flux rates
// directly from the committed secular plate velocity field in O(N + E) without running a Picard velocity solve.
void evaluateCommittedSecularPlateKinematics(const planetColumns::PlanetColumns& columns,
                                             PlateVelocitySolveOutput& output, core::WorkQueue* workQueue);

// Returns true when durationSeconds <= 10 yr (Day-Time / sub-decadal regime), fewer than 1% of columns exceed the
// crustal melt percolation threshold, and at least one column carries a nonzero committed secular plate velocity.
[[nodiscard]] bool canUseQuasiStaticSecularPlateFlow(const planetColumns::PlanetColumns& columns,
                                                     double durationSeconds) noexcept;

// Executes sub-geological quasi-static secular plate advection, damage evolution, and crustal differentiation over
// durationSeconds while keeping committed plate velocities, strain rates, and active slab-pull tractions continuous.
void executeQuasiStaticSecularTectonicsStep(planetColumns::PlanetColumns& columns, double durationSeconds,
                                            const planetColumns::CompactColumnGridGeometry& compactGeometry,
                                            std::size_t edgeChunkSize, std::size_t edgeChunkCount, bool refreshIsostasy,
                                            ColumnTectonicsStepScratch& scratch, ColumnTectonicsStepSummary& summary,
                                            core::WorkQueue* workQueue,
                                            ColumnSurfaceResurfacingOutput* surfaceResurfacingOut,
                                            double elapsedSeconds = chronology::planetGenerationEnd.epochSeconds);

} // namespace derivean::simulation::columnTectonics::detail
