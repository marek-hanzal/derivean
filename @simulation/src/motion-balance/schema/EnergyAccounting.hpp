#pragma once
#include "matter/schema/EndpointSum.hpp"

namespace derivean::simulation::motion::detail {
struct EnergyAccounting {
    world::EndpointSum internalEnergyChange;
    world::EndpointSum pressureWork;
    world::EndpointSum gravityWork;
    world::EndpointSum absolutePressureWork;
    world::EndpointSum absoluteGravityWork;
    world::EndpointSum absoluteRelativeGravityWork;
    world::EndpointSum absoluteThermalResidual;
    double kineticStorageAllowanceJoules = 0;
};
} // namespace derivean::simulation::motion::detail
