// Physical-geometric helpers for Operator 10 (MassWastingLandslidePass):
// Deterministic threshold-slope failure detection, deep coherent arcuate horseshoe headscarp excavation, conserved
// high-mobility debris-avalanche runout, and clean broad-hummock lobate avalanche tongues (Densmore, Ellis & Anderson
// 1998; Varnes 1978; Iverson 1997). ZERO spatially-varying dot-product fingerprint aliasing, zero abbreviations, <= 250 lines.
#pragma once

#include "landform-sculpture/FoldedSlabNoiseCommon.slang"
#include "meso-evolution/MesoEvolutionTypes.slang"

// Evaluates deterministic slope-failure susceptibility at a coarse candidate site for Operator 10.
// Returns float4(score, downslopeUnitEast, downslopeUnitSouth, localSlopeMagnitude).
float4 evaluateLandslideCandidateScore(Sampler2D elevationTexture, Sampler2D materialTexture, int2 candidateTexel,
                                       uint gridDimension, float cellSpacingMeters, float slopeThresholdTangent,
                                       float minimumFailureElevationMeters, int2 hashSeedCoordinate, uint triggerSeed) {
    const float centerElevation = sampleGridTexelNearest(elevationTexture, candidateTexel, gridDimension).x;
    const float eastElevation = sampleGridTexelNearest(elevationTexture, candidateTexel + int2(3, 0), gridDimension).x;
    const float westElevation = sampleGridTexelNearest(elevationTexture, candidateTexel + int2(-3, 0), gridDimension).x;
    const float southElevation = sampleGridTexelNearest(elevationTexture, candidateTexel + int2(0, 3), gridDimension).x;
    const float northElevation = sampleGridTexelNearest(elevationTexture, candidateTexel + int2(0, -3), gridDimension).x;

    const float2 gradientEastSouth =
        float2(eastElevation - westElevation, southElevation - northElevation) / max(6.0 * cellSpacingMeters, 1.0);
    const float localSlopeMagnitude = length(gradientEastSouth);
    if (localSlopeMagnitude < slopeThresholdTangent * 0.58 || centerElevation < minimumFailureElevationMeters) {
        return float4(0.0, 0.0, 1.0, localSlopeMagnitude);
    }
    const float2 downslopeUnit = -gradientEastSouth / max(localSlopeMagnitude, 1.0e-4);
    const int2 toeProbeTexel = candidateTexel + int2(round(downslopeUnit * 22.0));
    const float toeElevation = sampleGridTexelNearest(elevationTexture, toeProbeTexel, gridDimension).x;
    const float reliefDropMeters = centerElevation - toeElevation;
    if (reliefDropMeters < 68.0) {
        return float4(0.0, downslopeUnit.x, downslopeUnit.y, localSlopeMagnitude);
    }

    const float bedrockHardness = sampleGridTexelNearest(materialTexture, candidateTexel, gridDimension).x;
    const float seedBias = 0.85 + 0.30 * hashLatticeCellUnit(hashSeedCoordinate, triggerSeed ^ 0x5A7Du);
    const float slopeExcess = max(localSlopeMagnitude - slopeThresholdTangent * 0.50, 0.0);
    const float susceptibilityScore =
        (slopeExcess * 2.8 + smoothstep(68.0, 260.0, reliefDropMeters) * 1.45) * (1.22 - 0.48 * bedrockHardness) *
        seedBias;
    return float4(susceptibilityScore, downslopeUnit.x, downslopeUnit.y, localSlopeMagnitude);
}

// Evaluates deep crisp arcuate horseshoe headscarp & concave evacuation chute around a triggered failure site.
float evaluateArcuateHeadscarpCarveMeters(float2 domainHorizontalMeters, float2 scarCenterMeters, float2 downslopeUnit,
                                          float headscarpDropMeters, float scarLengthMeters, float scarHalfWidthMeters,
                                          uint seedSalt) {
    const float2 crossSlopeUnit = float2(-downslopeUnit.y, downslopeUnit.x);
    const float2 offsetMeters = domainHorizontalMeters - scarCenterMeters;
    const float alongDownslope = dot(offsetMeters, downslopeUnit);
    const float acrossSlope = dot(offsetMeters, crossSlopeUnit);

    const float rimWarp =
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.0018 + float2(1.9, -2.4), 2u, seedSalt ^ 0x61C3u) *
        scarHalfWidthMeters * 0.15;
    const float normalizedAcross = (acrossSlope + rimWarp * 0.55) / max(scarHalfWidthMeters, 90.0);
    const float acrossSquared = normalizedAcross * normalizedAcross;
    if (acrossSquared >= 1.24) {
        return 0.0;
    }

    const float crownAlongMeters = -scarLengthMeters * 0.62 * (1.0 - 0.86 * saturate(acrossSquared)) + rimWarp;
    const float chuteEndMeters = scarLengthMeters * 0.46 + rimWarp * 0.45;
    if (alongDownslope < crownAlongMeters - 65.0 || alongDownslope > chuteEndMeters + 160.0) {
        return 0.0;
    }

    const float headscarpWall = smoothstep(crownAlongMeters - 58.0, crownAlongMeters + 92.0, alongDownslope);
    const float chuteExitFade = 1.0 - smoothstep(chuteEndMeters - 220.0, chuteEndMeters + 150.0, alongDownslope);
    const float lateralBowl =
        evaluateSafeMesoNonNegativePower(1.0 - smoothstep(0.20, 1.02, abs(normalizedAcross)), 0.68);
    const float slumpProgress =
        saturate((alongDownslope - crownAlongMeters) / max(chuteEndMeters - crownAlongMeters, 60.0));
    const float rotationalStep =
        1.0 - 0.18 * smoothstep(0.16, 0.30, slumpProgress) * (1.0 - smoothstep(0.38, 0.56, slumpProgress));
    return headscarpDropMeters * headscarpWall * chuteExitFade * lateralBowl * rotationalStep;
}

// Fine 2048x2048 landslide projection: crisp arcuate horseshoe crown + smooth-sculpted broad macro hummock debris lobe.
// Strictly uses world-space band-limited noise (ZERO spatially-varying dot(P, u(P)) radial moire / fingerprint rings!).
void evaluateFineLandslideReliefProjection(float2 domainHorizontalMeters, float baseFineElevationMeters,
                                           float coarseDeltaMeters, float4 coarseTransientFlow,
                                           float effectiveOperatorWeight, float edgeGuard,
                                           MesoExtendedOperatorUniforms uniforms, out float finalElevationMetersOut,
                                           out float massWastingMaskMetersOut) {
    const float operatorWeight = effectiveOperatorWeight;
    const float hummockAmplitudeMeters = uniforms.landslideThresholdsAndRunout.w;
    const uint seedSalt = uniforms.passModeDimensionIterationAndSeed.w ^ uniforms.landslideSeedAndCounts.x;

    const float excavatedScarMeters = max(coarseTransientFlow.x, 0.0);
    const float depositedDebrisMeters = max(coarseTransientFlow.y, 0.0);

    // 1. Clean bold smooth-sculpted macro hummocks (140..260 m broad toma mounds & seamlessly feathered convex lobate
    //    apron — ZERO sharp cookie-cutter rim outline and ZERO radial fingerprint aliasing!).
    const float outsideScarGate = 1.0 - smoothstep(3.5, 18.0, excavatedScarMeters);
    const float smoothDebrisRamp = smoothstep(3.0, 24.0, depositedDebrisMeters) * outsideScarGate;
    const float broadTomaSwell =
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.0015 + float2(2.7, -1.9), 2u, seedSalt ^ 0x419Du);
    const float secondaryHummock =
        evaluateSimplexNoiseWithGradient2D(domainHorizontalMeters * 0.0023 + float2(-1.4, 3.3), seedSalt ^ 0x9B47u).x;
    const float hummockDeltaMeters =
        (broadTomaSwell * 0.62 + secondaryHummock * 0.38 + 0.32) * hummockAmplitudeMeters * 0.85 * smoothDebrisRamp;
    const float softToeFrontLift =
        16.0 * (1.0 - exp(-depositedDebrisMeters / 48.0)) * smoothDebrisRamp;

    // 2. Broad fractured rockfall headscarp facets (pure world-space band-limited rock facets, zero moire or rim crease!).
    const float scarMask = smoothstep(14.0, 48.0, excavatedScarMeters);
    const float craggyHeadwallFacets =
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.0018 + float2(2.1, -3.4), 2u, seedSalt ^ 0xC41Bu) *
        10.5;
    const float scarRoughnessMeters = craggyHeadwallFacets * scarMask;

    const float totalDeltaMeters =
        (coarseDeltaMeters + (hummockDeltaMeters + softToeFrontLift + scarRoughnessMeters) * operatorWeight) *
        edgeGuard;
    finalElevationMetersOut = max(baseFineElevationMeters + totalDeltaMeters, 16.0);
    massWastingMaskMetersOut = (excavatedScarMeters + depositedDebrisMeters * 1.15) * operatorWeight * edgeGuard;
}
