#pragma once

#include "camera/type/OrbitalDiagnosticOverlayMode.hpp"

#include <glm/vec3.hpp>

namespace derivean::engine::camera {

struct CameraState {
    // Surface camera state in local ENU coordinates (X=East, Y=Up, Z=-North).
    glm::vec3 surfacePositionMeters{0.0f, 1.62f, 0.0f};
    float surfaceYawRadians = 0.0f;
    float surfacePitchRadians = -0.18f;
    float surfaceWalkSpeedMetersPerSecond = 4.6f;
    float surfaceMoveSpeedMetersPerSecond = 12.0f;
    float eyeHeightAboveSurfaceMeters = 1.62f;
    bool isWalkModeEnabled = true;

    // Orbital planet preview state (3D sphere + 2:1 equirectangular flat map, unlit toggle & live GPU diagnostic overlays).
    float orbitalAzimuthRadians = 0.55f;
    float orbitalElevationRadians = 0.30f;
    float orbitalDistanceUnits = 26.0f;
    bool orbitalUnlitEnabled = false;
    bool orbitalFlatMapEnabled = false;
    float orbitalFlatCenterLonRadians = 0.0f;
    float orbitalFlatCenterLatRadians = 0.0f;
    float orbitalFlatZoom = 1.0f;
    OrbitalDiagnosticOverlayMode orbitalDiagnosticOverlayMode = OrbitalDiagnosticOverlayMode::NaturalSurface;

    float verticalFieldOfViewRadians = 1.082104f; // 62 deg default matching original DeRivean
};

} // namespace derivean::engine::camera
