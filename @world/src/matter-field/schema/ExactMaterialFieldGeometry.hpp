#pragma once
#include <array>
#include <boost/multiprecision/cpp_int.hpp>

namespace derivean::world {
using ExactMaterialFieldNumber = boost::multiprecision::cpp_rational;
using ExactMaterialFieldVector = std::array<ExactMaterialFieldNumber, 3>;

struct ExactMaterialFieldGeometry {
    ExactMaterialFieldNumber volumeCubicMeters;
    ExactMaterialFieldVector centroidMeters;
};
} // namespace derivean::world
