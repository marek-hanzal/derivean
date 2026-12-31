// Rugged, asymmetric fractured erosional remnant monoliths and jagged stepped spires for Regime 2: massive sweeping,
// fluted 30-35 deg asymmetric talus cones climbing 55-65% up the sides, topped by narrow crisp angular stepped caprock
// blades & spire needles (ZERO smooth cylinder symmetry, ZERO concentric base collars, ZERO basal moats).
// Strictly physical-geometric mechanisms — zero named geological entities.
#pragma once

#include "landform-sculpture/SteppedBlockStrataPrimitives.slang"

// Evaluates a rugged asymmetric fractured rock-monolith silhouette with wide, deeply-fluted lobate concave talus apron
// climbing 55-65% of total height beneath a narrow angular stepped caprock spire/blade.
float evaluateSteppedRemnantMonolithMeters(float2 domainHorizontalMeters, float2 centerMeters, float rotationRadians,
                                           float2 capAxesMeters, float2 apronAxesMeters, float2 buttressOffsetMeters,
                                           float2 buttressCapAxesMeters, float2 spillDirectionUnit,
                                           float mainCapHeightMeters, float buttressHeightMeters,
                                           float talusClimbFraction, float fractureArticulation, uint seedSalt,
                                           out float wallBandOut) {
    wallBandOut = 0.0;
    const float2 deltaMeters = domainHorizontalMeters - centerMeters;
    const float maximumBoundMeters = max(apronAxesMeters.x, apronAxesMeters.y) + length(buttressOffsetMeters) + 520.0;
    if (dot(deltaMeters, deltaMeters) > maximumBoundMeters * maximumBoundMeters) {
        return 0.0;
    }

    const float cosineAngle = cos(rotationRadians);
    const float sineAngle = sin(rotationRadians);
    const float2 localMeters = float2(deltaMeters.x * cosineAngle + deltaMeters.y * sineAngle,
                                      -deltaMeters.x * sineAngle + deltaMeters.y * cosineAngle);

    // Multi-scale irregular angular fracture warp + radiating talus-cone ribs (breaks ALL circular/cylinder symmetry!).
    const float2 coarseWarp = float2(
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00072 + float2(2.3, -1.7), 2u, seedSalt),
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00072 + float2(-3.1, 2.5), 2u, seedSalt ^ 0x4B2Du)) *
        (min(apronAxesMeters.x, apronAxesMeters.y) * 0.34);
    const float2 fractureWarp = float2(
        evaluateSimplexNoiseWithGradient2D(domainHorizontalMeters * 0.0021 + float2(-1.4, 3.6), seedSalt ^ 0x82A1u).x,
        evaluateSimplexNoiseWithGradient2D(domainHorizontalMeters * 0.0021 + float2(4.1, -2.2), seedSalt ^ 0xC137u).x) *
        (min(capAxesMeters.x, capAxesMeters.y) * 0.48);
    const float2 warpedLocal = localMeters + coarseWarp + fractureWarp;

    // Strong directional talus asymmetry: one flank spills a long sweeping debris fan while opposite face stays sheer.
    const float directionalBias = dot(normalize(deltaMeters + float2(1.0e-4, 0.0)), spillDirectionUnit);
    const float fanLobeNoise =
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00145 + float2(1.9, -2.8), 3u, seedSalt ^ 0x5E19u);
    const float apronStretch = lerp(0.66, 1.44, saturate(0.50 + 0.38 * directionalBias + 0.32 * fanLobeNoise));
    const float2 stretchedApronAxes = apronAxesMeters * apronStretch;

    // Wide strictly concave sweeping talus pyramid (climbs 55-65% of total height with radiating eroded buttress ribs,
    // using organic radial norm so outer debris aprons feather naturally into the plain without straight outer edges!).
    const float apronNorm = length(warpedLocal / max(stretchedApronAxes, float2(60.0, 60.0)));
    const float apronRadial = saturate(1.0 - apronNorm);
    const float radialAngle = atan2(warpedLocal.y, warpedLocal.x);
    const float radiatingDebrisRibs =
        evaluateSimplexNoiseWithGradient2D(float2(cos(radialAngle) * 2.6 + domainHorizontalMeters.x * 0.0005,
                                                  sin(radialAngle) * 2.6 + domainHorizontalMeters.y * 0.0005),
                                           seedSalt ^ 0x91A7u)
            .x *
        0.16;
    const float talusConeHeightMeters =
        mainCapHeightMeters * clamp(talusClimbFraction + 0.14 * directionalBias + radiatingDebrisRibs, 0.44, 0.72) *
        pow(apronRadial, 1.95);

    // Narrow angular fractured main caprock blade rising sharply out of the sweeping talus pyramid (crisp flat/stepped
    // sedimentary rock crown — zero rounded bullet/thumb tips!).
    const float capInnerNorm = evaluateBlockySuperellipseNorm(warpedLocal, capAxesMeters);
    const float capOuterNorm = evaluateBlockySuperellipseNorm(warpedLocal, capAxesMeters * 1.38 + float2(34.0, 34.0));
    const float capBlend = saturate((capInnerNorm - 1.0) / max(capInnerNorm / max(capOuterNorm, 1.0e-4) - 1.0, 0.22));
    const float capRise = 1.0 - smoothstep(0.0, 1.0, capBlend);
    const float capStepBenchNorm = evaluateBlockySuperellipseNorm(warpedLocal, capAxesMeters * 1.85 + float2(58.0, 58.0));
    const float capStepRise = 1.0 - smoothstep(0.82, 1.12, capStepBenchNorm);
    const float mainCapMeters =
        mainCapHeightMeters * lerp(0.92, 1.08, fractureArticulation) * (0.28 * capStepRise + 0.72 * capRise);

    // Offset stepped lower rock shoulder (fractured side bastion) breaking silhouette symmetry.
    const float2 buttressLocal = warpedLocal - buttressOffsetMeters;
    const float2 rotatedButtress = float2(buttressLocal.x * 0.80 - buttressLocal.y * 0.60,
                                          buttressLocal.x * 0.60 + buttressLocal.y * 0.80);
    const float buttressInnerNorm = evaluateBlockySuperellipseNorm(rotatedButtress, buttressCapAxesMeters);
    const float buttressOuterNorm =
        evaluateBlockySuperellipseNorm(rotatedButtress, buttressCapAxesMeters * 1.44 + float2(30.0, 30.0));
    const float buttressBlend =
        saturate((buttressInnerNorm - 1.0) / max(buttressInnerNorm / max(buttressOuterNorm, 1.0e-4) - 1.0, 0.22));
    const float buttressRise = 1.0 - smoothstep(0.0, 1.0, buttressBlend);
    const float buttressMeters = buttressHeightMeters * buttressRise;

    const float buttressApronNorm = length(rotatedButtress / max(stretchedApronAxes * 0.68, float2(60.0, 60.0)));
    const float buttressTalusMeters =
        buttressHeightMeters * 0.68 * pow(saturate(1.0 - buttressApronNorm), 1.90);

    // Seamless concave smooth-maximum fusion: tall sweeping talus climbs smoothly into crisp angular rock towers
    // with ZERO mid-wall collar bulge and ZERO flat saucer dish at the base!
    const float rockCastlesMeters = evaluateSmoothMaximumZeroPreserving(mainCapMeters, buttressMeters, 42.0);
    const float combinedTalusMeters = evaluateSmoothMaximumZeroPreserving(talusConeHeightMeters, buttressTalusMeters, 58.0);
    const float monolithMeters = evaluateSmoothMaximumZeroPreserving(rockCastlesMeters, combinedTalusMeters, 72.0);

    const float capWallBand = smoothstep(0.14, 0.45, capRise) * (1.0 - smoothstep(0.76, 0.94, capRise));
    const float buttressWallBand = smoothstep(0.14, 0.45, buttressRise) * (1.0 - smoothstep(0.76, 0.94, buttressRise));
    wallBandOut = saturate(max(capWallBand, buttressWallBand) * 1.35 *
                           smoothstep(combinedTalusMeters - 40.0, combinedTalusMeters + 55.0, rockCastlesMeters));
    return monolithMeters;
}

float evaluateWestParentOutlierPotential(float2 domainHorizontalMeters, float fractureArticulation) {
    // Western and southern standalone outliers are unified through evaluateSlenderSpirePairMeters below.
    return domainHorizontalMeters.x * 0.0 + fractureArticulation * 0.0;
}

float evaluateEastParentOutlierPotential(float2 domainHorizontalMeters, float fractureArticulation) {
    const float2 deltaMeters = domainHorizontalMeters - float2(3620.0, 760.0);
    if (dot(deltaMeters, deltaMeters) > 1650.0 * 1650.0) {
        return 0.0;
    }
    const float cosineAngle = cos(-0.62);
    const float sineAngle = sin(-0.62);
    const float2 localMeters = float2(deltaMeters.x * cosineAngle + deltaMeters.y * sineAngle,
                                      -deltaMeters.x * sineAngle + deltaMeters.y * cosineAngle);
    const float2 warp = float2(
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00062 + float2(2.7, -1.9), 2u, 43319u),
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00062 + float2(-3.2, 2.4), 2u, 43997u)) * 310.0;
    const float2 warped = localMeters + warp;
    const float innerNorm = evaluateBlockySuperellipseNorm(warped, float2(220.0, 108.0));
    const float outerNorm = evaluateBlockySuperellipseNorm(warped, float2(1280.0, 920.0));
    const float blend = saturate((innerNorm - 1.0) / max(innerNorm / max(outerNorm, 1.0e-4) - 1.0, 0.25));
    return 0.68 * pow(1.0 - smoothstep(0.0, 1.0, blend), 1.62) * lerp(0.80, 1.22, fractureArticulation);
}

// Evaluates all 3 dramatic Western & Southern standalone stepped remnant monolith complexes with sweeping asymmetric
// fluted 30-35 deg talus pyramids (climbing 55-65% up) and crisp angular stepped caprock blades & needles.
float evaluateSlenderSpirePairMeters(float2 domainHorizontalMeters, float fractureArticulation,
                                     float parentBlockTiltMeters, out float spireCliffBandOut) {
    float bandSouthWest = 0.0;
    // 1. Southwest stepped monolith: narrow elongated fractured caprock blade + lower side bastion atop a sweeping
    //    asymmetric gullied talus pyramid.
    const float southWestMonolithMeters = evaluateSteppedRemnantMonolithMeters(
        domainHorizontalMeters, float2(-940.0, 2240.0), 0.44, float2(165.0, 74.0), float2(1380.0, 1060.0),
        float2(245.0, -95.0), float2(92.0, 56.0), normalize(float2(0.76, 0.65)), 890.0, 620.0, 0.60,
        fractureArticulation, 41117u, bandSouthWest);

    float bandSouthernSpire = 0.0;
    // 2. Foreground twin-pinnacle remnant spire: crisp stepped angular caprock castle blade + lower detached rock
    //    bastion rising sharply from a massive sweeping asymmetric gullied 32-deg talus pyramid.
    const float southernSpireMeters = evaluateSteppedRemnantMonolithMeters(
        domainHorizontalMeters, float2(580.0, 3120.0), -0.54, float2(118.0, 56.0), float2(1260.0, 940.0),
        float2(295.0, -140.0), float2(66.0, 42.0), normalize(float2(-0.62, 0.78)), 760.0, 510.0, 0.58,
        fractureArticulation, 42223u, bandSouthernSpire);

    float bandFarWest = 0.0;
    // 3. Far-western weathered angular rock fin stepping off the western escarpment promontory.
    const float farWestSpireMeters = evaluateSteppedRemnantMonolithMeters(
        domainHorizontalMeters, float2(-3580.0, 620.0), 0.80, float2(132.0, 62.0), float2(1160.0, 900.0),
        float2(165.0, 96.0), float2(74.0, 46.0), normalize(float2(-0.74, 0.67)), 740.0, 480.0, 0.56,
        fractureArticulation, 44449u, bandFarWest);

    float combinedOutliers = evaluateSmoothMaximumZeroPreserving(southWestMonolithMeters, southernSpireMeters, 68.0);
    combinedOutliers = evaluateSmoothMaximumZeroPreserving(combinedOutliers, farWestSpireMeters, 64.0);
    const float tiltWeight = smoothstep(70.0, 340.0, combinedOutliers);
    spireCliffBandOut = saturate(max(bandSouthWest, max(bandSouthernSpire, bandFarWest)));
    return max(combinedOutliers + parentBlockTiltMeters * tiltWeight, 0.0);
}
