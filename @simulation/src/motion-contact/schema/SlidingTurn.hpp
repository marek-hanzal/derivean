#pragma once
#include "motion-contact/schema/SpinningSection.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <array>
#include <optional>

namespace derivean::simulation::motion {
struct SlidingTurn {
    world::Vector3Double axis;
    world::Vector3Double transverse;
    std::array<std::array<double, 4>, 2> transverseFractions{};
    double normalSpeedDifference{};
    std::optional<SpinningSection> spin{};
};
} // namespace derivean::simulation::motion
