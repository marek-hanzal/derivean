#pragma once

#include <glm/vec2.hpp>

namespace derivean::engine::regionalLandscape {

// Authoritative regional physical landscape sample interpolated from cached deterministic FastScape + Priority-Flood +
// nonlinear hillslope diffusion + differential lithology regional tiles (Braun & Willett 2013; Barnes et al. 2014;
// Roering, Kirchner & Dietrich 1999; docs/credits.md).
struct RegionalLandscapeSample {
    double elevationDeltaMeters = 0.0;
    glm::dvec2 gradientEastNorth{0.0, 0.0};
    double constructiveVolcanicDeltaMeters = 0.0;
    double fluvialIncisionDeltaMeters = 0.0;
    double glacialReliefDeltaMeters = 0.0;
    float drainageAreaLog = 0.0f;
    float exposedBedrockResistance = 0.5f;
    float exposedBedrockWeight = 0.0f;
    float sedimentAlluviumDepthMeters = 0.0f;
    float talusDepthMeters = 0.0f;
    float valleyChannelWeight = 0.0f;
    float faultFractureWeight = 0.0f;
    float lakeWaterDepthMeters = 0.0f;
    double lakeSurfaceElevationMeters = 0.0;
    float glacialTroughWeight = 0.0f;
    float volcanicConeWeight = 0.0f;
    float volcanicCalderaWeight = 0.0f;
    bool hasLakeSurface = false;
    bool applied = false;
};

} // namespace derivean::engine::regionalLandscape
