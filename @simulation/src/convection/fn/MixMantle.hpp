#pragma once

#include "convection/schema/MantleStep.hpp"
#include "magma/schema/MagmaOcean.hpp"
#include "planet/schema/StepProgress.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"
#include "time/fn/SimulationClockOperations.hpp"

namespace derivean::simulation::convection {

// Use the same operand for equivalent representations of a split instant.
inline double mantleSampleSeconds(time::SimulationClock target, time::SimulationClock start) {
    return time::computeSimulationClockDifferenceSeconds(time::normalizeSimulationClock(target),
                                                         time::normalizeSimulationClock(start));
}

// Only mutate the unpublished candidate. Zero duration evaluates the initial fluxes.
[[nodiscard]] bool mixMantle(magma::MagmaOcean& ocean, const sphere::VoronoiSphereGrid& grid,
                             time::SimulationClock confirmed, time::SimulationClock target, MantleContinuation& step,
                             planet::StepProgress* progress = nullptr);

} // namespace derivean::simulation::convection
