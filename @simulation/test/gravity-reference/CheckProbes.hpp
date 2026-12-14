#pragma once

#include "gravity-reference/ReferenceChecks.hpp"
#include "gravity/fn/Gravity.hpp"

namespace derivean::simulation::test::gravityReference {

inline void checkProbes(int& failures, const std::string& inputs, const DirectGravity& reference, Placement placement,
                        const gravity::GravityView& field) {
    for (std::size_t index = 0; index < probesMeters.size(); ++index) {
        const auto position = place(probesMeters[index], placement);
        const auto label = std::format("{} probe {} ({}, {}, {}) m ", inputs, index, position.coordinateX,
                                       position.coordinateY, position.coordinateZ);
        const auto sample = gravity::gravityAt(field, position);
        if (!sample) {
            requireSimulationCondition(failures, false, (label + sample.error()).c_str());
            continue;
        }
        const auto& expected = reference.probes[index];
        const auto acceleration = originalDirection(sample->accelerationMetersPerSecondSquared, placement);
        const auto direction = expected.accelerationMetersPerSecondSquared;
        const bool distant = index == distantProbeIndex;
        const double accelerationTolerance = distant ? distantAccelerationToleranceMetersPerSecondSquared : 2e-17;
        requireSimulationNear(failures, (label + "potential").c_str(), sample->potentialJoulesPerKilogram,
                              expected.potentialJoulesPerKilogram,
                              distant ? distantPotentialToleranceJoulesPerKilogram : 5e-16, "J/kg");
        checkVector(failures, label + "acceleration", acceleration, direction, accelerationTolerance, "m/s^2");
        requireSimulationNear(failures, (label + "magnitude").c_str(), computeVectorLength(acceleration),
                              computeVectorLength(direction), accelerationTolerance, "m/s^2");
        requireSimulationNear(failures, (label + "direction").c_str(), directionErrorRadians(acceleration, direction),
                              0, 2e-11, "rad");
    }
}
} // namespace derivean::simulation::test::gravityReference
