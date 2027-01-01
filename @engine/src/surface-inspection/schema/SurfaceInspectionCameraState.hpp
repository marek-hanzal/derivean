#pragma once

namespace derivean::engine::surfaceInspection {

// Observer camera pose at query time (altitudeMeters is above ground as accepted by surface-entry tools;
// eyeElevationMeters is above the reference sphere).
struct SurfaceInspectionCameraState {
    double latitudeDegrees = 0.0;
    double longitudeDegrees = 0.0;
    double altitudeMeters = 0.0;
    double eyeElevationMeters = 0.0;
    double yawDegrees = 0.0;
    double pitchDegrees = 0.0;
    double yawRadians = 0.0;
    double pitchRadians = 0.0;
    double verticalFieldOfViewDegrees = 0.0;
    double chartEastMeters = 0.0;
    double chartSouthMeters = 0.0;
    bool flying = false;

    [[nodiscard]] bool operator==(const SurfaceInspectionCameraState&) const = default;
};

} // namespace derivean::engine::surfaceInspection
