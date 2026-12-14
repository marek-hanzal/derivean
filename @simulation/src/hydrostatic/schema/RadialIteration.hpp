#pragma once
#include "hydrostatic/schema/RadialError.hpp"
#include "hydrostatic/schema/RadialInput.hpp"
#include "hydrostatic/schema/RadialSolution.hpp"

namespace derivean::simulation::hydrostatic {
// Owns its inputs and unpublished candidate. Only iterateRadial may advance it.
struct RadialIteration {
    RadialInput input;
    RadialSolution solution;
    bool converged{};
    std::optional<RadialError> error{};
};
} // namespace derivean::simulation::hydrostatic
