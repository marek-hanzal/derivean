#pragma once

#include <cstdint>

namespace derivean::simulation::columnFracture {

struct MembraneSolveReport {
    std::uint32_t iterations = 0U;
    double relativeResidual = 0.0;
};

} // namespace derivean::simulation::columnFracture
