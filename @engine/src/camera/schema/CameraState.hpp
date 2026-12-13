#pragma once

namespace derivean::engine::camera {

struct CameraState {
    double orbitalAzimuthRadians = 0.55;
    float orbitalElevationRadians = 0.30f;
    float orbitalDistanceUnits = 26.0f;
    float verticalFieldOfViewRadians = 1.082104f; // 62 deg default matching original DeRivean
};

} // namespace derivean::engine::camera
