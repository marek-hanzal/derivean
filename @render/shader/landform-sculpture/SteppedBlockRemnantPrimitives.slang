// Rugged, asymmetric fractured erosional remnant monoliths and stepped rock spires for Regime 2: clean, compact,
// smooth concave ~30-32 deg talus pedestals feathering quietly into a calm flat plain (ZERO sprawling fluted wax
// skirts, ZERO concentric collar rings, ZERO basal moats), topped by craggy angular stepped caprock blades & bastions.
// Strictly physical-geometric mechanisms — zero named geological entities.
#pragma once

#include "landform-sculpture/SteppedBlockStrataPrimitives.slang"

// Evaluates a craggy asymmetric fractured rock tower atop a compact smooth concave 30-32 deg talus pedestal that
// blends seamlessly into the flat surrounding plain without fluted wax skirts or concentric base collars.
float evaluateSteppedRemnantMonolithMeters(float2 domainHorizontalMeters, float2 centerMeters, float rotationRadians,
                                           float2 capAxesMeters, float2 apronAxesMeters, float2 buttressOffsetMeters,
                                           float2 buttressCapAxesMeters, float2 spillDirectionUnit,
                                           float mainCapHeightMeters, float buttressHeightMeters,
                                           float talusClimbFraction, float fractureArticulation, uint seedSalt,
                                           out float wallBandOut) {
    wallBandOut = 0.0;
    const float2 deltaMeters = domainHorizontalMeters - centerMeters;
    const float maximumBoundMeters = max(apronAxesMeters.x, apronAxesMeters.y) + length(buttressOffsetMeters) + 420.0;
    if (dot(deltaMeters, deltaMeters) > maximumBoundMeters * maximumBoundMeters) {
        return 0.0;
    }

    const float cosineAngle = cos(rotationRadians);
    const float sineAngle = sin(rotationRadians);
    const float2 localMeters = float2(deltaMeters.x * cosineAngle + deltaMeters.y * sineAngle,
                                      -deltaMeters.x * sineAngle + deltaMeters.y * cosineAngle);

    // Crisp angular conjugate fracture warp strictly on the rock tower walls (breaks cylinder symmetry into faceted
    // craggy rock columns without wrinkling the smooth outer talus pedestal!).
    const float2 towerCoarseWarp = float2(
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.0013 + float2(2.3, -1.7), 2u, seedSalt),
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.0013 + float2(-3.1, 2.5), 2u, seedSalt ^ 0x4B2Du)) *
        (min(capAxesMeters.x, capAxesMeters.y) * 0.72);
    const float2 towerJointWarp = float2(
        evaluateSimplexNoiseWithGradient2D(domainHorizontalMeters * 0.0038 + float2(-1.4, 3.6), seedSalt ^ 0x82A1u).x,
        evaluateSimplexNoiseWithGradient2D(domainHorizontalMeters * 0.0038 + float2(4.1, -2.2), seedSalt ^ 0xC137u).x) *
        (min(capAxesMeters.x, capAxesMeters.y) * 0.44);
    const float2 warpedTowerLocal = localMeters + towerCoarseWarp + towerJointWarp;

    // Gentle low-frequency warp ONLY for the compact talus pedestal (smooth organic footprint, zero wax fluting!).
    const float2 smoothApronWarp = float2(
        evaluateSimplexNoiseWithGradient2D(domainHorizontalMeters * 0.00085 + float2(1.9, -2.4), seedSalt ^ 0x5E19u).x,
        evaluateSimplexNoiseWithGradient2D(domainHorizontalMeters * 0.00085 + float2(-2.6, 3.1), seedSalt ^ 0x7C23u).x) *
        (min(apronAxesMeters.x, apronAxesMeters.y) * 0.20);
    const float2 warpedApronLocal = localMeters + smoothApronWarp;

    // Compact, C2-seamless concave ~30-32 deg debris apron feathering invisibly into the flat plain (zero base ring!).
    const float directionalBias = dot(normalize(deltaMeters + float2(1.0e-4, 0.0)), spillDirectionUnit);
    const float apronStretch = lerp(0.82, 1.22, saturate(0.50 + 0.40 * directionalBias));
    const float2 stretchedApronAxes = apronAxesMeters * apronStretch;
    const float apronNorm = length(warpedApronLocal / max(stretchedApronAxes, float2(80.0, 80.0)));
    const float apronRadial = saturate(1.0 - apronNorm);
    const float talusConeHeightMeters =
        mainCapHeightMeters * clamp(talusClimbFraction + 0.06 * directionalBias, 0.32, 0.48) *
        pow(apronRadial, 2.95);

    // Craggy angular stepped rock-tower crown rising cleanly out of the smooth concave pedestal (zero pudding dome!).
    const float capInnerNorm = evaluateBlockySuperellipseNorm(warpedTowerLocal, capAxesMeters);
    const float capOuterNorm = evaluateBlockySuperellipseNorm(warpedTowerLocal, capAxesMeters * 1.22 + float2(22.0, 22.0));
    const float capBlend = saturate((capInnerNorm - 1.0) / max(capInnerNorm / max(capOuterNorm, 1.0e-4) - 1.0, 0.16));
    const float capRise = 1.0 - smoothstep(0.0, 1.0, capBlend);
    const float capStepBenchNorm =
        evaluateBlockySuperellipseNorm(warpedTowerLocal, capAxesMeters * 1.56 + float2(42.0, 42.0));
    const float capStepRise = 1.0 - smoothstep(0.86, 1.08, capStepBenchNorm);
    const float mainCapMeters =
        mainCapHeightMeters * lerp(0.94, 1.06, fractureArticulation) * (0.28 * capStepRise + 0.72 * capRise);

    // Offset stepped side bastion breaking silhouette symmetry into an authentic twin-crested monolith tower.
    const float2 buttressLocal = warpedTowerLocal - buttressOffsetMeters;
    const float2 rotatedButtress = float2(buttressLocal.x * 0.80 - buttressLocal.y * 0.60,
                                          buttressLocal.x * 0.60 + buttressLocal.y * 0.80);
    const float buttressInnerNorm = evaluateBlockySuperellipseNorm(rotatedButtress, buttressCapAxesMeters);
    const float buttressOuterNorm =
        evaluateBlockySuperellipseNorm(rotatedButtress, buttressCapAxesMeters * 1.26 + float2(20.0, 20.0));
    const float buttressBlend =
        saturate((buttressInnerNorm - 1.0) / max(buttressInnerNorm / max(buttressOuterNorm, 1.0e-4) - 1.0, 0.16));
    const float buttressRise = 1.0 - smoothstep(0.0, 1.0, buttressBlend);
    const float buttressMeters = buttressHeightMeters * buttressRise;

    const float2 buttressApronLocal = warpedApronLocal - buttressOffsetMeters;
    const float buttressApronNorm = length(buttressApronLocal / max(stretchedApronAxes * 0.68, float2(70.0, 70.0)));
    const float buttressTalusMeters =
        buttressHeightMeters * 0.44 * pow(saturate(1.0 - buttressApronNorm), 2.90);

    // Clean concave smooth-maximum fusion: compact smooth talus base seamlessly meets craggy vertical rock towers.
    const float rockCastlesMeters = evaluateSmoothMaximumZeroPreserving(mainCapMeters, buttressMeters, 36.0);
    const float combinedTalusMeters = evaluateSmoothMaximumZeroPreserving(talusConeHeightMeters, buttressTalusMeters, 46.0);
    const float monolithMeters = evaluateSmoothMaximumZeroPreserving(rockCastlesMeters, combinedTalusMeters, 52.0);

    const float capWallBand = smoothstep(0.14, 0.45, capRise) * (1.0 - smoothstep(0.76, 0.94, capRise));
    const float buttressWallBand = smoothstep(0.14, 0.45, buttressRise) * (1.0 - smoothstep(0.76, 0.94, buttressRise));
    wallBandOut = saturate(max(capWallBand, buttressWallBand) * 1.35 *
                           smoothstep(combinedTalusMeters - 30.0, combinedTalusMeters + 45.0, rockCastlesMeters));
    return monolithMeters;
}

float evaluateWestParentOutlierPotential(float2 domainHorizontalMeters, float fractureArticulation) {
    return domainHorizontalMeters.x * 0.0 + fractureArticulation * 0.0;
}

float evaluateEastParentOutlierPotential(float2 domainHorizontalMeters, float fractureArticulation) {
    const float2 deltaMeters = domainHorizontalMeters - float2(3620.0, 760.0);
    if (dot(deltaMeters, deltaMeters) > 1450.0 * 1450.0) {
        return 0.0;
    }
    const float cosineAngle = cos(-0.62);
    const float sineAngle = sin(-0.62);
    const float2 localMeters = float2(deltaMeters.x * cosineAngle + deltaMeters.y * sineAngle,
                                      -deltaMeters.x * sineAngle + deltaMeters.y * cosineAngle);
    const float2 warp = float2(
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00062 + float2(2.7, -1.9), 2u, 43319u),
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00062 + float2(-3.2, 2.4), 2u, 43997u)) * 270.0;
    const float2 warped = localMeters + warp;
    const float innerNorm = evaluateBlockySuperellipseNorm(warped, float2(220.0, 108.0));
    const float outerNorm = evaluateBlockySuperellipseNorm(warped, float2(1120.0, 820.0));
    const float blend = saturate((innerNorm - 1.0) / max(innerNorm / max(outerNorm, 1.0e-4) - 1.0, 0.25));
    return 0.68 * pow(1.0 - smoothstep(0.0, 1.0, blend), 1.65) * lerp(0.84, 1.16, fractureArticulation);
}

// Evaluates all 3 Western & Southern standalone stepped rock towers with compact, smooth concave 30-32 deg pedestals
// blending quietly into the calm flat plain (zero sprawling wax skirts or concentric collars).
float evaluateSlenderSpirePairMeters(float2 domainHorizontalMeters, float fractureArticulation,
                                     float parentBlockTiltMeters, out float spireCliffBandOut) {
    float bandSouthWest = 0.0;
    const float southWestMonolithMeters = evaluateSteppedRemnantMonolithMeters(
        domainHorizontalMeters, float2(-940.0, 2240.0), 0.44, float2(168.0, 78.0), float2(720.0, 580.0),
        float2(225.0, -90.0), float2(92.0, 56.0), normalize(float2(0.76, 0.65)), 890.0, 620.0, 0.40,
        fractureArticulation, 41117u, bandSouthWest);

    float bandSouthernSpire = 0.0;
    const float southernSpireMeters = evaluateSteppedRemnantMonolithMeters(
        domainHorizontalMeters, float2(580.0, 3120.0), -0.54, float2(126.0, 62.0), float2(640.0, 510.0),
        float2(245.0, -120.0), float2(70.0, 44.0), normalize(float2(-0.62, 0.78)), 760.0, 510.0, 0.39,
        fractureArticulation, 42223u, bandSouthernSpire);

    float bandFarWest = 0.0;
    const float farWestSpireMeters = evaluateSteppedRemnantMonolithMeters(
        domainHorizontalMeters, float2(-3580.0, 620.0), 0.80, float2(134.0, 66.0), float2(590.0, 470.0),
        float2(155.0, 88.0), float2(74.0, 46.0), normalize(float2(-0.74, 0.67)), 740.0, 480.0, 0.38,
        fractureArticulation, 44449u, bandFarWest);

    float combinedOutliers = evaluateSmoothMaximumZeroPreserving(southWestMonolithMeters, southernSpireMeters, 52.0);
    combinedOutliers = evaluateSmoothMaximumZeroPreserving(combinedOutliers, farWestSpireMeters, 48.0);
    const float tiltWeight = smoothstep(70.0, 340.0, combinedOutliers);
    spireCliffBandOut = saturate(max(bandSouthWest, max(bandSouthernSpire, bandFarWest)));
    return max(combinedOutliers + parentBlockTiltMeters * tiltWeight, 0.0);
}
