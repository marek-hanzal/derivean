#pragma once
#include <array>

namespace derivean::simulation::initialEquilibrium {
struct Load {
    std::array<double, 3> meanRisePascals{};
    double risePascals{};
    double bindingEnergyJoules{};
};
} // namespace derivean::simulation::initialEquilibrium
