#pragma once

#include "multiscale-field/schema/MultiscaleFieldContext.hpp"
#include "regional-landscape/schema/MesoscaleStratifiedSample.hpp"

namespace derivean::engine::surfaceExplorer {

// Combined canonical relief displacement, exact combined tangent slope magnitude, and optical feedback weights
// produced by the Regional Physical Landscape Solver + 16 m Mesoscale Stratified Solver coupled with Stage 3 coastal &
// aeolian surficial laws.
struct MultiscaleLandformEvaluation {
    double elevationDeltaMeters = 0.0;
    double tectonicElevationDeltaMeters = 0.0;
    double fluvialElevationDeltaMeters = 0.0;
    double glacialVolcanicElevationDeltaMeters = 0.0;
    double coastalAeolianElevationDeltaMeters = 0.0;
    double combinedSlopeMagnitude = -1.0;
    double preBenchSlopeMagnitude = -1.0;
    float exposedBedrockBoost = 0.0f;
    float canyonWallExposure = 0.0f;
    float seaCliffExposureWeight = 0.0f;
    float talusApronWeight = 0.0f;
    float fractureBrecciaWeight = 0.0f;
    float riparianWetnessBoost = 0.0f;
    float alluvialFloorWeight = 0.0f;
    float beachSandWeight = 0.0f;
    float shorePlatformWeight = 0.0f;
    float duneSandWeight = 0.0f;
    float yardangScourWeight = 0.0f;
    float glacialCirqueWallWeight = 0.0f;
    float glacialMoraineWeight = 0.0f;
    float volcanicConeWeight = 0.0f;
    float volcanicCalderaWeight = 0.0f;
    float sedimentaryBedResistance = 0.5f;
    float regionalDrainageAreaLog = 0.0f;
    float regionalSedimentAlluviumDepthMeters = 0.0f;
    float regionalTalusDepthMeters = 0.0f;
    float regionalValleyChannelWeight = 0.0f;
    float regionalFaultFractureWeight = 0.0f;
    float regionalLakeWaterDepthMeters = 0.0f;
    double regionalLakeSurfaceElevationMeters = 0.0;
    bool hasRegionalLakeSurface = false;
    bool usedRegionalLandscapeSolver = false;
    bool applied = false;
    regionalLandscape::MesoscaleStratifiedSample mesoscaleStratified{};
    multiscaleField::MultiscaleFieldContext multiscaleField{};
    bool hasMultiscaleField = false;
};

} // namespace derivean::engine::surfaceExplorer
