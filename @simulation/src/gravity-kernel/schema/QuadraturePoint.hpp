#pragma once

#include <array>

namespace derivean::simulation::gravity::kernel {

struct QuadraturePoint {
    std::array<double, 4> barycentric;
    double massFraction;
};

} // namespace derivean::simulation::gravity::kernel
