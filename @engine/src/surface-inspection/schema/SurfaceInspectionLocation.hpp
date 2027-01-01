#pragma once

#include "surface-inspection/schema/SurfaceInspectionHitSource.hpp"
#include "surface-inspection/schema/SurfaceInspectionTargetKind.hpp"
#include "surface-inspection/schema/SurfaceMeshLevelOfDetailBand.hpp"

#include <glm/vec3.hpp>

namespace derivean::engine::surfaceInspection {

// Section 1: where the ray landed, which mesh band draws it, and the local surface geometry.
struct SurfaceInspectionLocation {
    SurfaceInspectionTargetKind targetKind = SurfaceInspectionTargetKind::ScreenRay;
    SurfaceInspectionHitSource hitSource = SurfaceInspectionHitSource::None;
    SurfaceMeshLevelOfDetailBand meshLevelOfDetailBand = SurfaceMeshLevelOfDetailBand::BandCFar;
    double screenNormalizedX = 0.5;
    double screenNormalizedY = 0.5;
    double latitudeDegrees = 0.0;
    double longitudeDegrees = 0.0;
    double altitudeMeters = 0.0;
    double elevationAboveReferenceMeters = 0.0;
    double seaLevelReferenceMeters = 0.0;
    glm::dvec3 worldPositionMeters{0.0, 0.0, 0.0};
    double localChartEastMeters = 0.0;
    double localChartSouthMeters = 0.0;
    double hitDistanceMeters = 0.0;
    glm::dvec3 surfaceNormalWorldUnit{0.0, 1.0, 0.0};
    double slopeDegrees = 0.0;
    double aspectDegrees = 0.0;
    int raymarchStepCount = 0;

    [[nodiscard]] bool operator==(const SurfaceInspectionLocation&) const = default;
};

} // namespace derivean::engine::surfaceInspection
