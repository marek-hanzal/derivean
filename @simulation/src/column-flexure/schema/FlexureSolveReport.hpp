#pragma once

#include <cstdint>

namespace derivean::simulation::columnFlexure {

struct FlexureSolveReport {
    std::uint32_t iterations = 0U;
    double relativeResidual = 0.0;
    bool converged = true;
};

} // namespace derivean::simulation::columnFlexure
