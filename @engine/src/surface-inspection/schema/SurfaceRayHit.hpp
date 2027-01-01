#pragma once

#include "surface-inspection/schema/SurfaceInspectionHitSource.hpp"

#include <glm/vec3.hpp>

namespace derivean::engine::surfaceInspection {

// Raw planet-centered ray intersection against the live surface (heights are meters above the reference sphere).
struct SurfaceRayHit {
    bool hit = false;
    SurfaceInspectionHitSource hitSource = SurfaceInspectionHitSource::None;
    glm::dvec3 rayOriginWorldMeters{0.0, 0.0, 0.0};
    glm::dvec3 rayDirectionWorldUnit{0.0, -1.0, 0.0};
    glm::dvec3 hitWorldPositionMeters{0.0, 0.0, 0.0};
    glm::dvec3 hitUnitDirection{0.0, 1.0, 0.0};
    glm::dvec3 surfaceNormalWorldUnit{0.0, 1.0, 0.0};
    double hitDistanceMeters = 0.0;
    double hitElevationMeters = 0.0;
    double solidElevationMeters = 0.0;
    double fluidSurfaceElevationMeters = 0.0;
    double mesoElevationDeltaMeters = 0.0;
    double curvaturePerMeter = 0.0;
    bool hasFluidSurface = false;
    bool mesoDeltaApplied = false;
    int raymarchStepCount = 0;

    [[nodiscard]] bool operator==(const SurfaceRayHit&) const = default;
};

} // namespace derivean::engine::surfaceInspection
