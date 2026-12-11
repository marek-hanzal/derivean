#pragma once

#include "camera/schema/OrbitalDiagnosticOverlayMode.hpp"

namespace derivean::engine::camera {

struct CameraState {
    // Orbital planet preview state (3D sphere + 2:1 equirectangular flat map, unlit toggle & live GPU diagnostic
    // overlays). Double-precision azimuth prevents cumulative spin-tracking drift across sub-second publications.
    double orbitalAzimuthRadians = 0.55;
    float orbitalElevationRadians = 0.30f;
    float orbitalDistanceUnits = 26.0f;
    bool orbitalUnlitEnabled = false;
    bool orbitalFlatMapEnabled = false;
    float orbitalFlatCenterLongitudeRadians = 0.0f;
    float orbitalFlatCenterLatitudeRadians = 0.0f;
    float orbitalFlatZoom = 1.0f;
    OrbitalDiagnosticOverlayMode orbitalDiagnosticOverlayMode = OrbitalDiagnosticOverlayMode::NaturalSurface;

    float verticalFieldOfViewRadians = 1.082104f; // 62 deg default matching original DeRivean
};

} // namespace derivean::engine::camera
