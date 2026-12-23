#pragma once

// Matches OceanWaveFieldUniforms.hpp byte-for-byte (144 bytes).
// Carries the authoritative dominant stereographic cube-face basis, double-precision chart-origin tile and capillary
// phase UVs, two-scale JONSWAP RMS wave amplitudes, active local-flow water disk fade bounds, Stokes 2nd-order
// steepness, capillary slope scale, resolved tile slope variances, elapsed physical time, and sea-ice wave damping.
struct OceanWaveFieldUniforms {
    // xyz: dominant cube face normal (world unit), w: stereographic scaled radius (2 * planetRadius / 1.12) [m].
    float4 faceNormalWorldAndScaledRadiusMeters;
    // xyz: dominant cube face horizontal tangent (world unit), w: swell RMS amplitude [m].
    float4 faceHorizontalWorldAndSwellAmplitudeMeters;
    // xyz: dominant cube face vertical tangent (world unit), w: chop RMS amplitude [m].
    float4 faceVerticalWorldAndChopAmplitudeMeters;
    // xyz: active water localFlow center in chart meters on reference sphere, w: localFlow edge fade start [m].
    float4 localFlowCenterChartAndFadeStartMeters;
    // xyz: dominant wind direction (world unit), w: localFlow edge fade end [m] (<= 0 when no active water localFlow).
    float4 dominantWindWorldAndFadeEndMeters;
    // x: bounded Stokes 2nd-order steepness [1/m], y: capillary slope scale, z: swell slope variance, w: chop variance.
    float4 stokesSteepnessCapillaryAndSlopeVariances;
    // x: elapsed seconds [s], y: effective significant wave height [m], z: sea-ice damping [0, 1], w: active (> 0.5).
    float4 elapsedSecondsWaveHeightIceDampingAndActive;
    // xy: wrapped [0, 1) swell tile phase at explorer.up (L = 256.0 m), zw: wrapped [0, 1) chop tile phase (L = 41.3 m).
    float4 chartOriginTilePhaseCoordinates;
    // xy: wrapped [0, 1) rotated+advected primary capillary origin phase (4.7 m), zw: secondary (1.65 m).
    float4 chartOriginCapillaryPhaseCoordinates;
};
