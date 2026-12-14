#pragma once
#include "matter/schema/EndpointSum.hpp"
#include <array>

namespace derivean::simulation::motion::detail {
struct MotionIntegralSums {
    world::EndpointSum kineticEnergy;
    std::array<world::EndpointSum, 3> angularMomentum;
};
} // namespace derivean::simulation::motion::detail
