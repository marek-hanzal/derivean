#pragma once
#include "material-geometry/schema/ExactPosition.hpp"
#include <boost/multiprecision/cpp_int.hpp>

namespace derivean::world {
using ExactMaterialFieldNumber = boost::multiprecision::cpp_rational;
using ExactMaterialFieldVector = ExactPosition;

struct ExactMaterialFieldGeometry {
    ExactMaterialFieldNumber volumeCubicMeters;
    ExactMaterialFieldVector centroidMeters;
};
} // namespace derivean::world
