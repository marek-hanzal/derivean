#pragma once
#include "material-geometry/schema/SpaceBox.hpp"
#include "matter-query/schema/AngularMomentumReading.hpp"
#include "matter-query/schema/QueryNumericalQuality.hpp"
#include "matter-query/schema/VolumeContribution.hpp"
#include "matter/schema/MaterialFields.hpp"
#include <memory>
#include <optional>
#include <vector>

namespace derivean::world {
struct VolumeReading {
    std::shared_ptr<const MaterialFields> fields;
    double queryCubicMeters = 0;
    double occupiedCubicMeters = 0;
    std::vector<VolumeContribution> contributions;
    std::vector<ComponentMass> components;
    double internalEnergyJoules = 0;
    Vector3Double momentumKilogramMetersPerSecond;
    std::optional<AngularMomentumReading> angularMomentum;
    SpaceBox box{};
    QueryNumericalQuality quality = QueryNumericalQuality::estimated;
};
} // namespace derivean::world
