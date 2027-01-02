#pragma once

#include <glm/vec3.hpp>

namespace derivean::render::volumetricClouds {

// Interactive 3D volumetric airflow, vorticity, moisture, and thermal buoyancy impulse injected into the toroidal
// GPU cloud advection grid (flight wake, volcanic/impact updrafts, explosions, or debug vortex/wind probes).
struct VolumetricCloudImpulse {
    // Center in chart coordinates: x = eastMeters, y = altitudeMeters above planet datum, z = southMeters.
    glm::vec3 chartPositionMeters{0.0f, 0.0f, 0.0f};
    // Gaussian spatial influence radius [m].
    float radiusMeters = 350.0f;
    // Direct 3D airflow velocity impulse in chart (east, up, south) [m/s].
    glm::vec3 velocityMetersPerSecond{0.0f, 0.0f, 0.0f};
    // Swirling tangential vorticity impulse around the local vertical axis [rad/s].
    float vorticityStrengthPerSecond = 0.0f;
    // Local condensed moisture/density delta in [-1, +1] (positive injects cloud/steam, negative clears a gap).
    float moistureDelta = 0.0f;
    // Upward thermal buoyancy acceleration/velocity contribution [m/s].
    float thermalBuoyancyMetersPerSecond = 0.0f;
};

} // namespace derivean::render::volumetricClouds
