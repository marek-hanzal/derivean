#pragma once
#include "hydrostatic/schema/RadialError.hpp"
#include "hydrostatic/schema/RadialInput.hpp"
#include "hydrostatic/schema/RadialSolution.hpp"
#include <utility>

namespace derivean::simulation::hydrostatic {
// Owns its inputs and unpublished candidate. Only iterateRadial may advance it.
struct RadialIteration {
    RadialInput input;
    RadialSolution solution;
    bool converged{};
    std::optional<RadialError> error{};
    // Present only during a conditional replay from a different admissible phase.
    std::optional<RadialSolution> phaseReference{};
    // Shell indices and trial pressures for the outward search, if the inward search runs first.
    std::vector<std::pair<std::size_t, double>> outwardProbes{};
};
} // namespace derivean::simulation::hydrostatic
