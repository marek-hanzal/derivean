#pragma once

#include "gravity-reference/Assembly.hpp"
#include "gravity/schema/GravitySample.hpp"
#include "gravity/schema/VolumeGravity.hpp"

namespace derivean::simulation::test::gravityReference {

// The reference only uses the result schemas. Each assembly torque is integrated at the mass nodes directly.
struct DirectGravity {
    Vector3Double centerOfMassMeters{};
    std::array<double, 3> massesKilograms{};
    std::array<gravity::GravitySample, probesMeters.size()> probes{};
    std::array<gravity::VolumeGravity, 3> volumes{};
    std::array<Vector3Double, 3> torquesAboutSystemNewtonMeters{};
    double mutualEnergyJoules = 0;
    double potentialEnergyJoules = 0;
};

DirectGravity integrateAssembly(const world::MaterialFields& fields, int order);
} // namespace derivean::simulation::test::gravityReference
