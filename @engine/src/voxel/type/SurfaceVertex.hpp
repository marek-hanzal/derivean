#pragma once

namespace derivean::engine::voxel {

// Shared vertex layout for authoritative 3D voxel geometry and 3D orbital globe geometry.
struct SurfaceVertex {
    float positionX = 0.0f;
    float positionY = 0.0f;
    float positionZ = 0.0f;

    float normalX = 0.0f;
    float normalY = 1.0f;
    float normalZ = 0.0f;

    float temperatureKelvin = 2200.0f;
    float elevationOffsetMeters = 0.0f;
    float flowSpeedMetersPerSecond = 0.0f;
    float ambientOcclusionFactor = 1.0f;

    float cellCoordinateU = 0.0f;
    float cellCoordinateV = 0.0f;
};

} // namespace derivean::engine::voxel
