#pragma once

namespace derivean::engine::surfaceExplorer {

// Combined canonical LOD-independent relief displacement, exact combined tangent slope magnitude, and optical
// feedback weights produced by the 3-stage multiscale landform cascade (T3A tectonic -> T3B fluvial/talus ->
// T3C coastal/aeolian). Strictly independent of mesh resolution or filter width.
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
    bool applied = false;
};

} // namespace derivean::engine::surfaceExplorer
