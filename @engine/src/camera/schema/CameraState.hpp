#pragma once

namespace derivean::engine::camera {

struct CameraState {
    double orbitalAzimuthRadians = 0.55;
    float orbitalElevationRadians = 0.30f;
    float orbitalDistanceUnits = 20.0f;
    float verticalFieldOfViewRadians = 1.082104f; // 62 deg default
    bool orbitalFlatMapEnabled = false;
    float orbitalFlatZoom = 0.92f;
    float orbitalFlatCenterLongitudeRadians = 0.0f;
    float orbitalFlatCenterLatitudeRadians = 0.0f;
    bool orbitalUnlitEnabled = false;
};

} // namespace derivean::engine::camera
