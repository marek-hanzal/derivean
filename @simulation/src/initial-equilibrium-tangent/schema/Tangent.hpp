#pragma once
#include <vector>

namespace derivean::simulation::initialEquilibrium {
struct Tangent {
    std::vector<double> gravityNewtonsPerMeter;
    std::vector<double> diagonalNewtonsPerMeter;
};
} // namespace derivean::simulation::initialEquilibrium
