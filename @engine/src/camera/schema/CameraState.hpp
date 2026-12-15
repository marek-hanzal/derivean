#pragma once

#include "camera/fn/OrbitalGlobeConstants.hpp"
#include "camera/fn/OrbitalOrientationOperations.hpp"
#include "camera/schema/OrbitalOrientation.hpp"

namespace derivean::engine::camera {

struct CameraState {
    double orbitalAzimuthRadians = 0.55;
    float orbitalElevationRadians = 0.30f;
    OrbitalOrientation orbitalOrientation = orbitalOrientationFromSpherical(0.55, 0.30);
    float orbitalDistanceUnits = defaultOrbitalDistanceUnits;
    float verticalFieldOfViewRadians = defaultOrbitalVerticalFieldOfViewRadians;
    bool orbitalFlatMapEnabled = false;
    float orbitalFlatZoom = 1.0f;
    float orbitalFlatCenterLongitudeRadians = 0.0f;
    float orbitalFlatCenterLatitudeRadians = 0.0f;
    bool orbitalDaylightEnabled = true;
};

} // namespace derivean::engine::camera
