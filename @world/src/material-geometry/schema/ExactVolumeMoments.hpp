#pragma once
#include "material-geometry/schema/ExactPosition.hpp"
#include <array>
#include <boost/multiprecision/cpp_int.hpp>

namespace derivean::world {
struct ExactVolumeMoments {
    boost::multiprecision::cpp_rational volumeCubicMeters;
    ExactPosition firstMomentMetersToFourth;
    std::array<ExactPosition, 3> secondMomentMetersToFifth;
};
} // namespace derivean::world
