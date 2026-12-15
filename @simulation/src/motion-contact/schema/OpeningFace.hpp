#pragma once
#include <cstddef>

namespace derivean::simulation::motion {
struct OpeningFace {
    std::size_t side;
    std::size_t corner;
    double normalSpeedMetersPerSecond;
};
} // namespace derivean::simulation::motion
