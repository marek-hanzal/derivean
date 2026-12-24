#pragma once

namespace derivean::engine::surfaceExplorer {

// Canonical LOD-independent coastal geomorphology and wind-sculpted aeolian landform relief sample with exact
// analytical tangent gradients and continuous physical surface-optics exposure weights.
struct CoastalAndAeolianLandformSample {
    double elevationDeltaMeters = 0.0;
    double coastalElevationDeltaMeters = 0.0;
    double aeolianElevationDeltaMeters = 0.0;
    double gradientEast = 0.0;
    double gradientNorth = 0.0;
    float seaCliffRatio = 0.0f;
    float seaCliffExposureWeight = 0.0f;
    float shorePlatformWeight = 0.0f;
    float beachSandWeight = 0.0f;
    float duneSandWeight = 0.0f;
    float yardangScourWeight = 0.0f;
    float exposedBedrockBoost = 0.0f;
};

} // namespace derivean::engine::surfaceExplorer
