#pragma once

#include "time/schema/SimulationClock.hpp"

#include <cstddef>
#include <memory>
#include <vector>

namespace derivean::simulation::convection {

// Exact solver inputs at the start of the open physical step. Uniform
// fractions remain in the inventory. No link to previous steps or snapshots.
struct MantleStep {
    time::SimulationClock clock{};
    time::SimulationClock end{};
    std::vector<double> specificEnthalpy;
    std::vector<double> reducedPressure;
    std::vector<double> outward;
    std::vector<double> lateral;
    std::vector<std::size_t> tracers;
    std::vector<double> tracerMasses;
};

using MantleContinuation = std::shared_ptr<const MantleStep>;

} // namespace derivean::simulation::convection
