// Pure physical-geometric Sahara / Namib composite megadune field (draa): 11 non-periodic sweeping S-curved sinuous
// ridge chains with 4 exact Y-junction bifurcations, razor-crisp ~33 deg leeward slip-faces vs silky ~12 deg windward
// backs, wide flat interdune gassi corridors, broad oblique secondary dunes sweeping across windward flanks, and an
// asymmetric upwind stony hamada corner with 2 bold angular rocky inselbergs trailing smooth sand-shadow tails.
// Cohesive physical-geometric composite megadune field owner (253 lines, zero abbreviations).
#pragma once

#include "landform-sculpture/FoldedSlabNoiseCommon.slang"
#include "meso-evolution/MesoEvolutionTypes.slang"

float evaluateSmoothToeFillet(float normalizedHeight, float filletWidth) {
    if (normalizedHeight <= -filletWidth) { return 0.0; }
    if (normalizedHeight >= filletWidth) { return normalizedHeight; }
    const float shifted = normalizedHeight + filletWidth;
    return (shifted * shifted) / max(4.0 * filletWidth, 1.0e-4);
}

float computeMegaduneCenterlineOffsetMeters(float clampedProgress, float chordLengthMeters, float primaryArcMeters,
                                            float secondaryArcMeters, uint seedSalt) {
    const float archEnvelope = sin(clampedProgress * 3.14159265);
    const float organicWanderMeters =
        evaluateSimplexFractalNoise2D(float2(clampedProgress * 2.15 + 1.3, 2.7), 2u, seedSalt ^ 0x3A17u) *
        min(chordLengthMeters * 0.092, 310.0) * archEnvelope;
    return archEnvelope * primaryArcMeters + sin(clampedProgress * 6.28318530) * secondaryArcMeters +
           organicWanderMeters;
}

float2 resolveLeewardNormalUnit(float2 tangentUnit, float2 windUnit) {
    const float2 candidate = float2(-tangentUnit.y, tangentUnit.x);
    return (dot(candidate, windUnit) < 0.0) ? (-candidate) : candidate;
}

float2 evaluateMegaduneChainCrestPointMeters(float2 startMeters, float2 endMeters, float primaryArcMeters,
                                             float secondaryArcMeters, float2 windUnit, uint seedSalt,
                                             float alongProgress) {
    const float2 chordVector = endMeters - startMeters;
    const float chordLengthMeters = max(length(chordVector), 100.0);
    const float2 leewardNormalUnit = resolveLeewardNormalUnit(chordVector / chordLengthMeters, windUnit);
    const float clampedProgress = saturate(alongProgress);
    const float offsetMeters = computeMegaduneCenterlineOffsetMeters(
        clampedProgress, chordLengthMeters, primaryArcMeters, secondaryArcMeters, seedSalt);
    return lerp(startMeters, endMeters, clampedProgress) + leewardNormalUnit * offsetMeters;
}

// Evaluates ONE sweeping S-curved asymmetric megadune chain (~33 deg leeward slip-face, ~12 deg windward backslope).
void accumulateCompositeMegaduneChain(float2 domainHorizontalMeters, float2 startMeters, float2 endMeters,
                                      float primaryArcMeters, float secondaryArcMeters, float peakHeightMeters,
                                      float startTaperFraction, float endTaperFraction, float2 windUnit,
                                      uint seedSalt, inout float maximumSandMeters, inout float primaryCrestShield,
                                      inout float windwardFlankWeight) {
    const float2 chordVector = endMeters - startMeters;
    const float chordLengthMeters = max(length(chordVector), 100.0);
    const float2 tangentUnit = chordVector / chordLengthMeters;
    const float2 leewardNormalUnit = resolveLeewardNormalUnit(tangentUnit, windUnit);
    const float2 relativeMeters = domainHorizontalMeters - startMeters;
    const float alongProgress = dot(relativeMeters, tangentUnit) / chordLengthMeters;
    if (alongProgress < -0.08 || alongProgress > 1.08) { return; }
    const float clampedProgress = saturate(alongProgress);
    const float centerlineOffsetMeters = computeMegaduneCenterlineOffsetMeters(
        clampedProgress, chordLengthMeters, primaryArcMeters, secondaryArcMeters, seedSalt);
    const float signedAcrossMeters = dot(relativeMeters, leewardNormalUnit) - centerlineOffsetMeters;

    const float startRamp = (startTaperFraction > 0.005) ? smoothstep(-0.02, startTaperFraction, alongProgress)
                                                         : smoothstep(-0.03, 0.035, alongProgress);
    const float endRamp = (endTaperFraction > 0.005) ? (1.0 - smoothstep(1.0 - endTaperFraction, 1.02, alongProgress))
                                                     : (1.0 - smoothstep(0.965, 1.03, alongProgress));
    const float saddleUndulation =
        0.74 + 0.34 * evaluateSimplexNoiseWithGradient2D(float2(clampedProgress * 2.6 + 0.9, 4.3), seedSalt ^ 0x6C49u).x;
    const float localHeightMeters = max(peakHeightMeters * startRamp * endRamp * saddleUndulation, 0.0);
    if (localHeightMeters <= 0.2) { return; }

    const float leewardRunMeters = max(localHeightMeters / 0.66, 22.0);
    const float stossRunMeters = max(localHeightMeters / 0.195, 78.0);
    const float brinkBevelMeters = clamp(localHeightMeters * 0.09, 7.5, 13.0);
    const float beveledRadius = sqrt(signedAcrossMeters * signedAcrossMeters + brinkBevelMeters * brinkBevelMeters);
    const float leewardDistanceMeters = 0.5 * (signedAcrossMeters + beveledRadius);
    const float stossDistanceMeters = 0.5 * (-signedAcrossMeters + beveledRadius);
    const float stossDropFraction =
        1.0 - evaluateSafeMesoNonNegativePower(saturate(1.0 - stossDistanceMeters / stossRunMeters), 1.50);
    maximumSandMeters = max(
        maximumSandMeters,
        evaluateSmoothToeFillet(1.0 - leewardDistanceMeters / leewardRunMeters - stossDropFraction, 0.10) *
            localHeightMeters);
    primaryCrestShield = max(primaryCrestShield,
                             (1.0 - smoothstep(0.0, leewardRunMeters * 1.24, leewardDistanceMeters)) *
                                 (1.0 - smoothstep(0.0, stossRunMeters * 0.26, stossDistanceMeters)) *
                                 smoothstep(8.0, 42.0, localHeightMeters));
    windwardFlankWeight = max(windwardFlankWeight,
                              smoothstep(stossRunMeters * 0.22, stossRunMeters * 0.52, stossDistanceMeters) *
                                  (1.0 - smoothstep(stossRunMeters * 0.88, stossRunMeters * 1.48, stossDistanceMeters)) *
                                  smoothstep(18.0, 75.0, localHeightMeters));
}

// Broad organic oblique secondary asymmetric dunes (~360..460 m spacing, ~16..28 m tall) sweeping predominantly across
// broad windward flanks and patchy sand sheets (fading softly into open gassi floors & away from primary crests!).
float evaluateSecondarySuperimposedDunesMeters(float2 domainHorizontalMeters, float2 windUnit,
                                               float primaryCrestShield, float windwardFlankWeight, float hamadaMask,
                                               uint seedSalt) {
    const float2 obliqueWindUnit = float2(windUnit.x * 0.9063 - windUnit.y * 0.4226,
                                          windUnit.x * 0.4226 + windUnit.y * 0.9063);
    const float2 obliqueCrossUnit = float2(-obliqueWindUnit.y, obliqueWindUnit.x);
    const float alongMeters = dot(domainHorizontalMeters, obliqueWindUnit);
    const float crossMeters = dot(domainHorizontalMeters, obliqueCrossUnit);

    const float phaseWarpMeters =
        evaluateSimplexFractalNoise2D(float2(alongMeters * 0.00022 + 2.1, crossMeters * 0.00056 - 1.4), 2u,
                                      seedSalt ^ 0x419Du) *
        165.0;
    const float continuousPhase = ((alongMeters + phaseWarpMeters) / 415.0) * 6.283185307;
    const float skewedPhase = continuousPhase - 0.58 * sin(continuousPhase) - 0.14 * sin(2.0 * continuousPhase);
    const float asymmetricProfile =
        evaluateSafeMesoNonNegativePower(smoothstep(0.12, 1.0, 1.0 - abs(cos(skewedPhase * 0.5))), 1.35);

    const float broadPatchMask = smoothstep(
        0.38, 0.80,
        evaluateSimplexFractalNoise2D(float2(alongMeters * 0.00032 - 1.7, crossMeters * 0.00062 + 3.2), 2u,
                                      seedSalt ^ 0x8B71u) *
                0.5 +
            0.5);
    const float amplitudeEnvelope = saturate(windwardFlankWeight * 0.92 + broadPatchMask * 0.42) *
                                    (1.0 - smoothstep(0.14, 0.65, primaryCrestShield)) * (1.0 - hamadaMask);
    return asymmetricProfile * amplitudeEnvelope * 26.0;
}

// Evaluates ONE bold angular wind-carved rocky inselberg outcrop + its long smooth downwind sand-shadow tail.
void evaluateInselbergWithLeeDriftMeters(float2 domainHorizontalMeters, float2 outcropCenterMeters,
                                         float2 halfExtentsMeters, float rockHeightMeters, float tailLengthMeters,
                                         float2 windUnit, uint seedSalt, inout float rockMetersOut,
                                         inout float leeDriftSandMetersOut) {
    const float2 crossUnit = float2(-windUnit.y, windUnit.x);
    const float2 offsetMeters = domainHorizontalMeters - outcropCenterMeters;
    const float alongMeters = dot(offsetMeters, windUnit);
    const float crossMeters = dot(offsetMeters, crossUnit);

    const float2 rockWarp = float2(
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.0017 + float2(1.4, -2.3), 2u, seedSalt ^ 0x29C1u),
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.0017 + float2(-2.7, 1.6), 2u, seedSalt ^ 0x51A7u)) *
                            74.0;
    const float radialNormalized =
        length((float2(alongMeters, crossMeters) + rockWarp) / max(halfExtentsMeters, float2(90.0, 90.0)));
    if (radialNormalized < 1.38) {
        const float3 cragField = evaluateErodedRidgedMultifractal2D(
            domainHorizontalMeters, 0.0019, 3u, 2.02, 0.48, 0.20, 0.72, 0.22, 0.36, seedSalt ^ 0x7E13u);
        const float coreMass = evaluateSafeMesoNonNegativePower(1.0 - smoothstep(0.05, 1.04, radialNormalized), 0.78);
        const float talusSkirt =
            0.24 * evaluateSafeMesoNonNegativePower(1.0 - smoothstep(0.66, 1.34, radialNormalized), 1.85);
        rockMetersOut = max(rockMetersOut, max(coreMass * (0.76 + 0.34 * cragField.x), talusSkirt) * rockHeightMeters);
    }

    if (alongMeters > -halfExtentsMeters.x * 0.30 && alongMeters < tailLengthMeters * 1.05) {
        const float tailProgress = saturate((alongMeters + halfExtentsMeters.x * 0.18) / max(tailLengthMeters, 240.0));
        const float tailHalfWidth = max(halfExtentsMeters.y * lerp(1.02, 0.14, tailProgress), 32.0);
        const float tailCurve =
            evaluateSimplexNoiseWithGradient2D(float2(tailProgress * 1.6 + 1.1, 3.7), seedSalt ^ 0x9C41u).x * 68.0 *
            sin(tailProgress * 3.14159265);
        const float crossFraction = abs(crossMeters - tailCurve) / tailHalfWidth;
        if (crossFraction < 1.18) {
            const float driftMeters = evaluateSmoothToeFillet(1.0 - crossFraction, 0.14) *
                                      smoothstep(-halfExtentsMeters.x * 0.24, halfExtentsMeters.x * 0.30, alongMeters) *
                                      evaluateSafeMesoNonNegativePower(1.0 - tailProgress, 1.30) * rockHeightMeters *
                                      0.56;
            leeDriftSandMetersOut = max(leeDriftSandMetersOut, driftMeters);
        }
    }
}

void evaluateAridDeflationBasinAndSandSheet(float2 domainHorizontalMeters, MesoTectonicStratigraphyUniforms uniforms,
                                            out float elevationMetersOut, out float initialSandMetersOut,
                                            out float structuralSharpnessOut) {
    const uint seedSalt = uniforms.passModeDimensionSeedAndFlags.z;
    const float baseElevationMeters = uniforms.tectonicBaseSlopeAndAmplitude.x;
    const float2 rawWind = uniforms.basinFloorAndSandSupply.zw;
    const float2 windUnit = rawWind / max(length(rawWind), 1.0e-4);

    // 1. Asymmetric stony hamada corner (far ENE upwind margin) with 2 bold rocky inselbergs + sand-shadow tails!
    const float hamadaWarp =
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00024 + float2(2.1, -1.6), 2u, seedSalt ^ 0x19D3u) *
        860.0;
    const float hamadaMask =
        smoothstep(-640.0, 720.0, (domainHorizontalMeters.x * 0.84 - domainHorizontalMeters.y * 0.54) - (2280.0 + hamadaWarp));
    const float stonyMicroRelief =
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00075 + float2(-1.3, 2.8), 3u, seedSalt ^ 0x4E2Bu) *
        5.5 * hamadaMask;

    float rockOutcropMeters = 0.0;
    float leeDriftSandMeters = 0.0;
    evaluateInselbergWithLeeDriftMeters(domainHorizontalMeters, float2(3280.0, -2380.0), float2(610.0, 295.0), 188.0,
                                        1960.0, windUnit, seedSalt ^ 0x1145u, rockOutcropMeters, leeDriftSandMeters);
    evaluateInselbergWithLeeDriftMeters(domainHorizontalMeters, float2(2820.0, -340.0), float2(490.0, 250.0), 148.0,
                                        1620.0, windUnit, seedSalt ^ 0x2279u, rockOutcropMeters, leeDriftSandMeters);
    const float rockExclusionMask = 1.0 - smoothstep(10.0, 44.0, rockOutcropMeters);

    // 2. Organic non-periodic network of 11 sweeping S-curved composite megadunes with 4 exact Y-junctions!
    const float2 spineTwoStart = float2(-2280.0, -4550.0);
    const float2 spineTwoEnd = float2(-1240.0, 4450.0);
    const float2 spineFourStart = float2(-540.0, -4500.0);
    const float2 spineFourEnd = float2(280.0, 4050.0);
    const float2 spineSevenStart = float2(960.0, -4300.0);
    const float2 spineSevenEnd = float2(2020.0, 4450.0);
    const float2 junctionOneStart = evaluateMegaduneChainCrestPointMeters(
        spineTwoStart, spineTwoEnd, -580.0, 275.0, windUnit, seedSalt ^ 0x203u, 0.44);
    const float2 junctionTwoStart = evaluateMegaduneChainCrestPointMeters(
        spineFourStart, spineFourEnd, 610.0, -285.0, windUnit, seedSalt ^ 0x407u, 0.58);
    const float2 junctionThreeStart = evaluateMegaduneChainCrestPointMeters(
        spineSevenStart, spineSevenEnd, -540.0, 245.0, windUnit, seedSalt ^ 0x70Du, 0.34);
    const float2 junctionFourStart = evaluateMegaduneChainCrestPointMeters(
        spineSevenStart, spineSevenEnd, -540.0, 245.0, windUnit, seedSalt ^ 0x70Du, 0.63);

    const float4 chainEndpoints[11] = {
        float4(-3980.0, -3350.0, -2960.0, 4450.0), float4(spineTwoStart, spineTwoEnd),
        float4(junctionOneStart, -3360.0, 3020.0), float4(spineFourStart, spineFourEnd),
        float4(junctionTwoStart, -1180.0, 4380.0), float4(-1520.0, -3950.0, -1040.0, -1250.0),
        float4(spineSevenStart, spineSevenEnd),    float4(junctionThreeStart, 280.0, -3560.0),
        float4(junctionFourStart, 460.0, 3940.0),  float4(2780.0, 420.0, 3620.0, 4380.0),
        float4(-4500.0, 880.0, -3800.0, 3880.0),
    };
    const float4 chainArcsHeightTaper[11] = {
        float4(440.0, -195.0, 142.0, 0.28), float4(-580.0, 275.0, 174.0, 0.16),
        float4(-250.0, 115.0, 122.0, 0.00), float4(610.0, -285.0, 184.0, 0.15),
        float4(240.0, -95.0, 118.0, 0.00),  float4(235.0, -85.0, 102.0, 0.34),
        float4(-540.0, 245.0, 162.0, 0.20), float4(210.0, -90.0, 110.0, 0.00),
        float4(-255.0, 105.0, 120.0, 0.00), float4(-340.0, 155.0, 138.0, 0.34),
        float4(220.0, -80.0, 92.0, 0.32),
    };
    const float chainEndTapers[11] = {0.14, 0.16, 0.34, 0.20, 0.26, 0.34, 0.16, 0.36, 0.34, 0.18, 0.28};
    const uint chainSeeds[11] = {0x101u, 0x203u, 0x305u, 0x407u, 0x509u, 0x60Bu,
                                 0x70Du, 0x80Fu, 0x911u, 0xA13u, 0xB15u};

    float primarySandMeters = 0.0;
    float primaryCrestShield = 0.0;
    float windwardFlankWeight = 0.0;
    [unroll]
    for (uint chainIndex = 0u; chainIndex < 11u; ++chainIndex) {
        const float4 ends = chainEndpoints[chainIndex];
        const float4 shape = chainArcsHeightTaper[chainIndex];
        accumulateCompositeMegaduneChain(domainHorizontalMeters, ends.xy, ends.zw, shape.x, shape.y, shape.z, shape.w,
                                         chainEndTapers[chainIndex], windUnit, seedSalt ^ chainSeeds[chainIndex],
                                         primarySandMeters, primaryCrestShield, windwardFlankWeight);
    }

    const float ergFadeFromHamada = 1.0 - smoothstep(0.32, 0.90, hamadaMask);
    const float secondarySandMeters = evaluateSecondarySuperimposedDunesMeters(
        domainHorizontalMeters, windUnit, primaryCrestShield, windwardFlankWeight, hamadaMask, seedSalt ^ 0xD271u);
    const float totalSandMeters =
        max(primarySandMeters * ergFadeFromHamada + secondarySandMeters * 0.85, leeDriftSandMeters) * rockExclusionMask;

    const float bedrockFloorMeters =
        baseElevationMeters + domainHorizontalMeters.x * uniforms.tectonicBaseSlopeAndAmplitude.y +
        domainHorizontalMeters.y * uniforms.tectonicBaseSlopeAndAmplitude.z + stonyMicroRelief;
    elevationMetersOut = max(bedrockFloorMeters + rockOutcropMeters + totalSandMeters, 24.0);
    initialSandMetersOut = totalSandMeters;
    structuralSharpnessOut = saturate(smoothstep(14.0, 56.0, rockOutcropMeters));
}
