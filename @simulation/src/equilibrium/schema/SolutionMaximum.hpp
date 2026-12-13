#pragma once

#include <array>
#include <limits>

namespace derivean::simulation::equilibrium::detail {

using Triple = std::array<double, 3>;

struct SolutionMaximum {
    double score = -std::numeric_limits<double>::infinity();
    Triple fractions{};
    std::array<Triple, 3> derivative{};
    bool ambiguous{};
};

} // namespace derivean::simulation::equilibrium::detail
