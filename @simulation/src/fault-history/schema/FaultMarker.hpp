#pragma once

#include "fault-response/schema/FaultResponse.hpp"
#include "time/schema/SimulationClock.hpp"
#include "world-vector/schema/Vector3Double.hpp"

namespace derivean::simulation::planet {

// Material coordinates on the outer interface. A marker samples the two
// sides of a contact within the stock. It holds no share of the inventory.
struct FaultMarker {
    world::Vector3Double direction{};
    world::Vector3Double normal{};
    FaultResponse response{};
    time::SimulationClock firstFailure{};
    double lengthMeters{};
    double depthMeters{};
    double accumulatedSlipMeters{};
    bool tensileFailure{};
    bool shearFailure{};
};

} // namespace derivean::simulation::planet
