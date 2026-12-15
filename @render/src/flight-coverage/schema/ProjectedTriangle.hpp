#pragma once
#include <array>
#include <cstddef>

namespace derivean::render::flightCoverage {
struct ProjectedTriangle {
    std::array<double, 3> horizontal{};
    std::array<double, 3> vertical{};
    double paddingPixels = 0;
    std::size_t region = 0;
    std::size_t drawCount = 0;
    bool crossesEye = false;
};
} // namespace derivean::render::flightCoverage
