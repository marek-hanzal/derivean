#pragma once

#include "vector/schema/Vector3Double.hpp"

namespace derivean::simulation::columnTectonics {

struct CellSlabDrivingForces {
    core::Vector3Double subductingPullForce{};
    core::Vector3Double overridingSuctionForce{};
    double maximumAdjacentSlabLoad = 0.0;
};

} // namespace derivean::simulation::columnTectonics
