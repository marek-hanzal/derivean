#pragma once

#include "multiscale-field/schema/MultiscaleFieldContext.hpp"
#include "regional-landscape/schema/MesoscaleStratifiedSample.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <glm/vec2.hpp>

namespace derivean::engine::regionalLandscape {

// Authoritative regional (~500 m) and mesoscale stratified (~16 m) landscape sample interpolated from cached
// deterministic FastScape + Priority-Flood + nonlinear hillslope diffusion + 3D stratified discontinuity/seepage tiles
// (Braun & Willett 2013; Barnes et al. 2014; Roering, Kirchner & Dietrich 1999; Okada 1985; Snow 1969;
// docs/credits.md), enriched on-demand with the pure Regional -> Meso -> Site multiscale field projection.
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
    MesoscaleStratifiedSample mesoscaleStratified{};
    multiscaleField::MultiscaleFieldContext multiscaleField{};
    bool hasMultiscaleField = false;
    glm::dvec2 prevailingWindEastNorth{0.0, 0.0};
    core::Vector3Double prevailingWindTangent{1.0, 0.0, 0.0};
    double prevailingWindSpeedMetersPerSecond = 0.0;
    double preservedImpactBasinWeight = 0.0;
    double preservedImpactBasinRadiusMeters = 0.0;
    double preservedImpactBasinRadialNormalized = 1.0;
    core::Vector3Double preservedImpactBasinOffsetTangent{0.0, 0.0, 0.0};
};

} // namespace derivean::engine::regionalLandscape
