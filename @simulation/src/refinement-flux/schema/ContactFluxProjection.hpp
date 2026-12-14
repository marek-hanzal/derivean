#pragma once
#include "material-geometry/schema/ExactPosition.hpp"

namespace derivean::simulation::transfer::detail {
struct ContactFluxProjection {
    world::ExactPosition centeredPosition{};
    world::ExactPosition densityGradient{};
};
} // namespace derivean::simulation::transfer::detail
