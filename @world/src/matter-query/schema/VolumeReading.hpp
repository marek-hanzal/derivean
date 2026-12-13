#pragma once
#include "matter-query/schema/VolumeContribution.hpp"
#include "matter/schema/MaterialFields.hpp"
#include <memory>

namespace derivean::world {
struct VolumeReading {
    std::shared_ptr<const MaterialFields> fields;
    double queryCubicMeters = 0;
    double occupiedCubicMeters = 0;
    std::vector<VolumeContribution> contributions;
    std::vector<ComponentMass> components;
    double internalEnergyJoules = 0;
    Vector3Double momentumKilogramMetersPerSecond;
};
} // namespace derivean::world
