// Band-limited geometric landform shaping primitives: tapered curved branching ridge arms, organic radial massif
// footprints, and curved corridor path distances. Strictly physical-geometric mechanisms — zero named entities.
#pragma once

#include "landform-sculpture/FoldedSlabNoiseCommon.slang"

// Smooth tapered curved ridge spine arm for macro watershed branching hierarchy (zero parallel belts, zero Voronoi).
float evaluateBranchingRidgeArmMeters(float2 sampleMeters, float2 startMeters, float2 endMeters,
                                      float lateralArcMeters, float startHeightMeters, float endHeightMeters,
                                      float leftWidthStartMeters, float leftWidthEndMeters,
                                      float rightWidthStartMeters, float rightWidthEndMeters,
                                      float shoulderWidthRatio, float crestRadiusMeters, float flankConcavityExponent,
                                      float heightTaperExponent) {
    const float2 axisVector = endMeters - startMeters;
    const float armLengthMeters = max(length(axisVector), 1.0);
    const float2 tangentUnit = axisVector / armLengthMeters;
    const float2 normalUnit = float2(-tangentUnit.y, tangentUnit.x);

    const float2 relativeMeters = sampleMeters - startMeters;
    const float alongMeters = dot(relativeMeters, tangentUnit);
    // C-infinity smooth start transition prevents any C0 slope fold crease across the alongMeters == 0 root plane
    // while keeping pitched natural ridge descent and zero-slope feathering at the outer tip.
    const float rawFraction = alongMeters / armLengthMeters;
    const float smoothAlongFraction = saturate(evaluateSmoothRamp(rawFraction, 0.11));
    const float arcOffsetMeters = lateralArcMeters * sin(smoothAlongFraction * 3.14159265);
    const float signedLateralMeters = dot(relativeMeters, normalUnit) - arcOffsetMeters;

    const float safeCrestRadiusMeters = max(crestRadiusMeters, 24.0);
    const float leftHalfWidthMeters = lerp(leftWidthStartMeters, leftWidthEndMeters, smoothAlongFraction);
    const float rightHalfWidthMeters = lerp(rightWidthStartMeters, rightWidthEndMeters, smoothAlongFraction);
    const float sideBlend = smoothstep(-safeCrestRadiusMeters, safeCrestRadiusMeters, signedLateralMeters);
    const float activeHalfWidthMeters = max(lerp(leftHalfWidthMeters, rightHalfWidthMeters, sideBlend), 60.0);

    const float rootCapMeters = max(0.5 * (leftWidthStartMeters + rightWidthStartMeters) * 0.68, 80.0);
    const float endCapMeters = max(0.5 * (leftWidthEndMeters + rightWidthEndMeters) * 1.15, 100.0);
    const float normalizedLateral = abs(signedLateralMeters) / activeHalfWidthMeters;
    const float normalizedStartCap = max(-alongMeters, 0.0) / rootCapMeters;
    const float normalizedEndCap = max(alongMeters - armLengthMeters, 0.0) / endCapMeters;
    const float normalizedRadius = sqrt(normalizedLateral * normalizedLateral +
                                        normalizedStartCap * normalizedStartCap +
                                        normalizedEndCap * normalizedEndCap);

    const float crestBevelFraction = safeCrestRadiusMeters / activeHalfWidthMeters;
    const float roundedRadius = evaluateBeveledAbsolute(normalizedRadius, crestBevelFraction);
    const float rimBevelFraction = max(crestBevelFraction * 0.90, 0.055);
    const float excessFlank =
        evaluateSmoothRamp(roundedRadius - shoulderWidthRatio, rimBevelFraction) -
        evaluateSmoothRamp(-shoulderWidthRatio, rimBevelFraction);
    const float normalizedFlank = saturate(excessFlank / max(1.0 - shoulderWidthRatio, 0.18));

    const float flankProfile = evaluateSafeLandformNonNegativePower(1.0 - normalizedFlank, flankConcavityExponent);
    const float spineRetention =
        evaluateSafeLandformNonNegativePower(1.0 - smoothAlongFraction, max(heightTaperExponent, 1.08));
    const float spineHeightMeters = lerp(endHeightMeters, startHeightMeters, spineRetention);
    return spineHeightMeters * flankProfile;
}

// Smooth radial massif envelope modulated by low-frequency simplex noise so outer footslopes feather organically
// to zero well inside the 10x10 km domain with zero visible square border or perimeter cliff.
float evaluateOrganicRadialFootprint(float2 domainHorizontalMeters, float2 massifCenterMeters,
                                     float innerFullRadiusMeters, float outerFadeRadiusMeters,
                                     float edgeWarpAmplitudeMeters, uint seedSalt) {
    const float2 deltaMeters = domainHorizontalMeters - massifCenterMeters;
    const float edgePerturbation =
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00024 + float2(1.9, -2.7), 2u, seedSalt) *
        edgeWarpAmplitudeMeters;
    const float warpedRadialMeters = length(deltaMeters) + edgePerturbation;
    const float organicRadialMask = 1.0 - smoothstep(innerFullRadiusMeters, outerFadeRadiusMeters, warpedRadialMeters);

    const float edgeDistance = max(abs(domainHorizontalMeters.x), abs(domainHorizontalMeters.y));
    const float boundaryClamp = 1.0 - smoothstep(4680.0, 4960.0, edgeDistance);
    return organicRadialMask * boundaryClamp;
}

// Smooth curved path distance for open sweeping troughs or meandering incised structural trenches.
float evaluateCurvedPathDistanceMeters(float2 sampleMeters, float2 startMeters, float2 endMeters,
                                       float primaryArcMeters, float secondaryArcMeters, out float pathFractionOut) {
    const float2 axisVector = endMeters - startMeters;
    const float pathLengthMeters = max(length(axisVector), 1.0);
    const float2 tangentUnit = axisVector / pathLengthMeters;
    const float2 normalUnit = float2(-tangentUnit.y, tangentUnit.x);

    const float2 relativeMeters = sampleMeters - startMeters;
    const float alongMeters = dot(relativeMeters, tangentUnit);
    const float clampedFraction = saturate(alongMeters / pathLengthMeters);
    pathFractionOut = clampedFraction;

    const float lateralCurveMeters =
        primaryArcMeters * sin(clampedFraction * 3.14159265) +
        secondaryArcMeters * sin(clampedFraction * 6.28318530);
    const float signedLateralMeters = dot(relativeMeters, normalUnit) - lateralCurveMeters;
    const float overshootMeters = (alongMeters < 0.0) ? (-alongMeters) : max(alongMeters - pathLengthMeters, 0.0);
    return sqrt(signedLateralMeters * signedLateralMeters + overshootMeters * overshootMeters);
}
