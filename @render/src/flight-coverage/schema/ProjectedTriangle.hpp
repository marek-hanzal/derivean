#pragma once
#include <array>
#include <cstddef>
#include <cstdint>

namespace derivean::render::flightCoverage {
struct ProjectedTriangle {
    std::array<double, 3> horizontal{};
    std::array<double, 3> vertical{};
    double paddingPixels = 0;
    std::size_t region = 0;
    std::size_t drawCount = 0;
    std::uint32_t point = 0;
    bool narrow = false;
    bool crossesEye = false;
};
} // namespace derivean::render::flightCoverage
