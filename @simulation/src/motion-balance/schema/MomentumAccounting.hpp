#pragma once
#include "matter/schema/EndpointSum.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <array>

namespace derivean::simulation::motion::detail {
struct MomentumAccounting {
    std::array<world::EndpointSum, 3> openingMomentum;
    std::array<world::EndpointSum, 3> linearChange;
    std::array<world::EndpointSum, 3> gravityLoad;
    std::array<world::EndpointSum, 3> pressureImpulse;
    std::array<world::EndpointSum, 3> gravityImpulse;
    std::array<world::EndpointSum, 3> centerTransport;
    world::EndpointSum mass;
    double absoluteMomentum = 0;
    double absolutePressureImpulse = 0;
    double absoluteGravityImpulse = 0;
    double absoluteGravityLoad = 0;
    double absoluteAngularMomentum = 0;
    double angularCoordinateAllowance = 0;
    double centerTransportAllowance = 0;
};
} // namespace derivean::simulation::motion::detail
