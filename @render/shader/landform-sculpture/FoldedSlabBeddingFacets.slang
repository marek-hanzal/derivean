// Macro relief stratigraphy phase helper — intentionally applies ZERO geometric elevation displacement on the 10x10 km
// macro mesh so fine rock stratigraphy stays strictly in local material shaders without periodic mesh hatching.
#pragma once

#include "landform-sculpture/FoldedSlabNoiseCommon.slang"

float evaluateCleanStructuralBeddingMeters(float2 domainHorizontalMeters, float macroElevationMeters,
                                           float rockExposure, float dipTangent, uint reliefRegimeIndex,
                                           float filterWidthMeters, out float strataPhaseOut) {
    const float broadAlong = domainHorizontalMeters.x * 0.00038 + domainHorizontalMeters.y * 0.00020;
    const float verticalFrequency =
        (reliefRegimeIndex == 2u) ? 0.0024 : ((reliefRegimeIndex == 3u) ? 0.0021 : 0.0018);
    const float broadVertical = macroElevationMeters * verticalFrequency - broadAlong * (dipTangent * 0.25);
    const float smoothVariation =
        evaluateSimplexNoiseWithGradient2D(float2(broadVertical, broadAlong), 22109u).x * 0.5 + 0.5;
    const float unusedParametersGuard = saturate(rockExposure) * 0.0 + max(filterWidthMeters, 0.0) * 0.0;
    strataPhaseOut = saturate(smoothVariation + unusedParametersGuard);
    return 0.0;
}
