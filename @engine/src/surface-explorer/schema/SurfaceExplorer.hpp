#pragma once

#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <optional>

namespace derivean::engine::surfaceExplorer {

struct SurfaceExplorer {
    glm::dvec3 east{1.0, 0.0, 0.0};
    glm::dvec3 up{0.0, 1.0, 0.0};
    glm::dvec3 south{0.0, 0.0, 1.0};
    glm::dvec2 chartMeters{0.0, 0.0};
    glm::uvec2 surfaceGridOriginCells{0U, 0U};
    double yawRadians = 0.45;
    double pitchRadians = -0.035;
    double altitudeMeters = 0.0;
    double radialVelocityMetersPerSecond = 0.0;
    glm::dvec2 horizontalVelocityMetersPerSecond{0.0, 0.0};
    // Streaming hint carrying the active chart flight velocity while flying (never alters physics or walking inertia).
    glm::dvec2 lastObservedFlightVelocityMetersPerSecond{0.0, 0.0};
    // Visual-only vertical eye offsets along local radial up; never alter physical feet or collision.
    double stepSmoothingOffsetMeters = 0.0;
    double landingDipOffsetMeters = 0.0;
    double landingDipVelocityMetersPerSecond = 0.0;
    bool flying = false;
    bool grounded = false;
    // Altitude is relative to the floor of this column's opening or, on a fresh landing, its top.
    bool insideSurfaceGap = false;
    // Authoritative radial feet elevation above the reference sphere during flight (immune to async tile loading).
    double absoluteFlightElevationMeters = 0.0;
    double synchronizedFlightAltitudeMeters = 0.0;
    bool hasAbsoluteFlightElevation = false;
    // Planet-fixed chart yaw offset preserves exact continuous steering direction across chart boundaries.
    std::optional<double> terrainChartYawOffsetRadians{};
};

[[nodiscard]] inline bool hasActiveAbsoluteFlightElevation(const SurfaceExplorer& explorer) noexcept {
    return explorer.flying && explorer.hasAbsoluteFlightElevation &&
           explorer.altitudeMeters == explorer.synchronizedFlightAltitudeMeters;
}

} // namespace derivean::engine::surfaceExplorer
