#pragma once
#include "hydrostatic/schema/RadialIteration.hpp"

namespace derivean::simulation::hydrostatic {
[[nodiscard]] std::expected<RadialIteration, RadialError> initializeRadial(RadialInput input);

// One fixed-point sweep without a clock. Only true permits use of iteration.solution.
[[nodiscard]] std::expected<bool, RadialError> iterateRadial(RadialIteration& iteration);

[[nodiscard]] std::expected<RadialSolution, RadialError> solveRadial(RadialInput input);
} // namespace derivean::simulation::hydrostatic
