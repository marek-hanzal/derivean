#pragma once

#include <array>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceOcclusion {

// Local 3D signed-distance wind-shadowing, dry overhead shelter, and 6-direction spatial enclosure probe output (#708).
struct SurfaceOcclusionProbeResult {
    glm::dvec3 unoccludedWindVelocityChartMetersPerSecond{0.0, 0.0, 0.0};
    glm::dvec3 shelteredWindVelocityChartMetersPerSecond{0.0, 0.0, 0.0};
    double unoccludedWindSpeedMetersPerSecond = 0.0;
    double shelteredWindSpeedMetersPerSecond = 0.0;
    double upwindWindExposureFraction = 1.0;
    double upwindBlockerDistanceMeters = 0.0;
    double overheadSkyExposureFraction = 1.0;
    double overheadClearanceMeters = 0.0;
    double precipitationExposureFraction = 1.0;
    double skyOpennessFraction = 1.0;
    double enclosureFraction = 0.0;
    double estimatedEnclosureFreePathMeters = 0.0;
    // Cardinal and upper-hemisphere clearances [m]: left, right, forward, backward, straight up, upwind-angled sky.
    std::array<double, 6U> probeClearanceMeters{};
};

} // namespace derivean::engine::surfaceOcclusion
