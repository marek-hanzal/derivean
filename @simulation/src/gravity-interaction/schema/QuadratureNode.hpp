#pragma once
#include <array>
#include <cstddef>

namespace derivean::simulation::gravity {
template <std::size_t cornerCount> struct QuadratureNode {
    std::array<double, cornerCount> coordinates;
    double weight;
};
} // namespace derivean::simulation::gravity
