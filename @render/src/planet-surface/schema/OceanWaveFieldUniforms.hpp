#pragma once

#include <glm/vec4.hpp>

namespace derivean::render::world {

// Matches OceanWaveFieldUniforms in OceanWaveFieldUniforms.slang byte-for-byte (144 bytes).
// Carries the authoritative dominant stereographic cube-face basis, double-precision chart-origin tile and capillary
// phase UVs, two-scale JONSWAP RMS wave amplitudes, active local-flow water disk fade bounds, Stokes 2nd-order
// steepness, capillary slope scale, resolved tile slope variances, elapsed physical time, and sea-ice wave damping.
struct alignas(16) OceanWaveFieldUniforms {
    // xyz: dominant cube face normal (world unit), w: stereographic scaled radius (2 * planetRadius / 1.12) [m].
    glm::vec4 faceNormalWorldAndScaledRadiusMeters{0.0f, 1.0f, 0.0f, 0.0f};
    // xyz: dominant cube face horizontal tangent (world unit), w: swell RMS amplitude [m].
    glm::vec4 faceHorizontalWorldAndSwellAmplitudeMeters{1.0f, 0.0f, 0.0f, 0.0f};
    // xyz: dominant cube face vertical tangent (world unit), w: chop RMS amplitude [m].
    glm::vec4 faceVerticalWorldAndChopAmplitudeMeters{0.0f, 0.0f, -1.0f, 0.0f};
    // xyz: active water localFlow center in chart meters on reference sphere, w: localFlow edge fade start [m].
    glm::vec4 localFlowCenterChartAndFadeStartMeters{0.0f, 0.0f, 0.0f, 0.0f};
    // xyz: dominant wind direction (world unit), w: localFlow edge fade end [m] (<= 0 when no active water localFlow).
    glm::vec4 dominantWindWorldAndFadeEndMeters{1.0f, 0.0f, 0.0f, 0.0f};
    // x: bounded Stokes 2nd-order steepness [1/m], y: capillary slope scale, z: swell slope variance, w: chop variance.
    glm::vec4 stokesSteepnessCapillaryAndSlopeVariances{0.0f, 0.0f, 0.0f, 0.0f};
    // x: elapsed seconds [s], y: effective significant wave height [m], z: sea-ice damping [0, 1], w: active (> 0.5).
    glm::vec4 elapsedSecondsWaveHeightIceDampingAndActive{0.0f, 0.0f, 1.0f, 0.0f};
    // xy: wrapped [0, 1) swell tile phase at explorer.up (L = 256.0 m), zw: wrapped [0, 1) chop tile phase (41.3 m).
    glm::vec4 chartOriginTilePhaseCoordinates{0.0f, 0.0f, 0.0f, 0.0f};
    // xy: wrapped [0, 1) rotated+advected primary capillary origin phase (4.7 m), zw: secondary (1.65 m).
    glm::vec4 chartOriginCapillaryPhaseCoordinates{0.0f, 0.0f, 0.0f, 0.0f};
};

static_assert(sizeof(OceanWaveFieldUniforms) == 144U);

} // namespace derivean::render::world
