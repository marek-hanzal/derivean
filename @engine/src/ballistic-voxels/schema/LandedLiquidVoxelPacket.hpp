#pragma once

#include <cstddef>
#include <glm/vec3.hpp>

namespace derivean::engine::ballisticVoxels {

// Mass- and thermal-energy-conserving packet emitted when a flying ballistic voxel lands into mobile liquid.
struct LandedLiquidVoxelPacket {
    std::size_t ejectaVoxelIndex = 0U;
    glm::dvec3 landingDirectionUnit{0.0, 1.0, 0.0};
    glm::dvec3 impactVelocityWorldMetersPerSecond{0.0, 0.0, 0.0};
    double volumeCubicMeters = 0.0;
    double massKilograms = 0.0;
    double temperatureKelvin = 1200.0;
    double specificHeatJoulesPerKilogramKelvin = 1200.0;
    double densityKilogramsPerCubicMeter = 2950.0;
    double impactSpeedMetersPerSecond = 0.0;
};

} // namespace derivean::engine::ballisticVoxels
