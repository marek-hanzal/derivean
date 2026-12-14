#pragma once
#include "matter-field/schema/ComponentDensity.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <optional>
#include <vector>

namespace derivean::world {
struct MaterialFieldSample {
    std::vector<ComponentDensity> components;
    double densityKilogramsPerCubicMeter;
    double internalEnergyJoulesPerCubicMeter;
    Vector3Double momentumKilogramMetersPerSecondPerCubicMeter;
    std::optional<Vector3Double> velocityMetersPerSecond;
};
} // namespace derivean::world
