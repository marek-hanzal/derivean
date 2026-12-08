#pragma once

struct CameraSubmergenceState {
    float depthMeters;
    float materialIndex;
    float temperatureKelvin;
    float padding;
    float4 outwardSurfaceNormal;
};
