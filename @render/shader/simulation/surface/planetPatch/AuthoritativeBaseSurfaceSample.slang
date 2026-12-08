#pragma once

#include "simulation/surface/planetPatch/SurfaceDelaunaySample.slang"

struct AuthoritativeBaseSurfaceSample {
    float bedrockElevationMeters;
    float thermalColumnDepthMeters;
    float baseTheta;
    float residualTheta;
    float clampedSpecificEnthalpy;
    float temperatureKelvin;
    float solidFraction;
    uint materialIndex;
    bool isRheologicallyLocked;
    bool wasClamped;
    uint matchedTriangleIndex;
    SurfaceDelaunaySample delaunaySample;
};
