// Fracture-unified standalone erosional remnant islands and slender spire monolith primitives for Regime 2 stepped
// tabular block relief: outliers share the exact parent-block conjugate fracture and banked escarpment physics with
// naturally warped, asymmetric, strictly-concave sweeping talus aprons (zero round pancakes, zero radial pleats).
#pragma once

#include "landform-sculpture/SteppedBlockStrataPrimitives.slang"

// Evaluates a strongly domain-warped, asymmetric two-lobe fractured rock remnant potential in [0, peakPotential].
// Uses a strictly concave outer decay exponent so the crown stays crisp/narrow while the outer pediment sweeps wide.
float evaluateFracturedRemnantIslandPotential(float2 domainHorizontalMeters, float2 centerMeters, float rotationRadians,
                                              float2 primaryInnerAxesMeters, float2 primaryOuterAxesMeters,
                                              float2 secondaryOffsetLocalMeters, float2 secondaryInnerAxesMeters,
                                              float2 secondaryOuterAxesMeters, float peakPotential,
                                              float decayExponent, float fractureArticulation, uint seedSalt) {
    const float2 deltaMeters = domainHorizontalMeters - centerMeters;
    const float boundingRadiusMeters =
        max(primaryOuterAxesMeters.x, primaryOuterAxesMeters.y) + length(secondaryOffsetLocalMeters) +
        max(secondaryOuterAxesMeters.x, secondaryOuterAxesMeters.y) + 320.0;
    if (dot(deltaMeters, deltaMeters) > boundingRadiusMeters * boundingRadiusMeters) {
        return 0.0;
    }

    const float cosineAngle = cos(rotationRadians);
    const float sineAngle = sin(rotationRadians);
    const float2 localMeters = float2(deltaMeters.x * cosineAngle + deltaMeters.y * sineAngle,
                                      -deltaMeters.x * sineAngle + deltaMeters.y * cosineAngle);

    // Multi-scale domain warp breaks all circular/elliptic symmetry into irregular spilling talus lobes & rock spurs.
    const float2 broadWarpMeters = float2(
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00054 + float2(2.7, -1.9), 2u, seedSalt),
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00054 + float2(-3.2, 2.4), 2u, seedSalt ^ 0x4B2Du)) *
        (min(primaryOuterAxesMeters.x, primaryOuterAxesMeters.y) * 0.30);
    const float2 fineJointWarpMeters = float2(
        evaluateSimplexNoiseWithGradient2D(domainHorizontalMeters * 0.00140 + float2(-1.4, 3.6), seedSalt ^ 0x82A1u).x,
        evaluateSimplexNoiseWithGradient2D(domainHorizontalMeters * 0.00140 + float2(4.1, -2.2), seedSalt ^ 0xC137u).x) *
        (min(primaryInnerAxesMeters.x, primaryInnerAxesMeters.y) * 0.26);
    const float2 warpedLocalMeters = localMeters + broadWarpMeters + fineJointWarpMeters;

    const float primaryInnerNorm = evaluateBlockySuperellipseNorm(warpedLocalMeters, primaryInnerAxesMeters);
    const float primaryOuterNorm = evaluateBlockySuperellipseNorm(warpedLocalMeters, primaryOuterAxesMeters);
    const float primaryBlend =
        saturate((primaryInnerNorm - 1.0) / max(primaryInnerNorm / max(primaryOuterNorm, 1.0e-4) - 1.0, 0.25));
    const float primaryMask = pow(1.0 - smoothstep(0.0, 1.0, primaryBlend), decayExponent);

    const float2 secondaryLocal = warpedLocalMeters - secondaryOffsetLocalMeters;
    const float2 rotatedSecondary = float2(secondaryLocal.x * 0.84 - secondaryLocal.y * 0.54,
                                           secondaryLocal.x * 0.54 + secondaryLocal.y * 0.84);
    const float secondaryInnerNorm = evaluateBlockySuperellipseNorm(rotatedSecondary, secondaryInnerAxesMeters);
    const float secondaryOuterNorm = evaluateBlockySuperellipseNorm(rotatedSecondary, secondaryOuterAxesMeters);
    const float secondaryBlend =
        saturate((secondaryInnerNorm - 1.0) / max(secondaryInnerNorm / max(secondaryOuterNorm, 1.0e-4) - 1.0, 0.25));
    const float secondaryMask = pow(1.0 - smoothstep(0.0, 1.0, secondaryBlend), decayExponent);

    const float combinedMask = evaluateSmoothMaximumZeroPreserving(primaryMask, secondaryMask * 0.82, 0.14);
    const float localFractureScale = lerp(0.88, 1.14, fractureArticulation);
    return peakPotential * combinedMask * localFractureScale;
}

// Evaluates the West-parent outlier islands (bold stepped foreground remnant + far-western weathered pinnacle)
// as native potential contributions into the uplifted western stratigraphic stack.
float evaluateWestParentOutlierPotential(float2 domainHorizontalMeters, float fractureArticulation) {
    // 1. Bold medium flat-topped stepped remnant monolith in the open south-west foreground plain.
    const float southWestMonolithPotential = evaluateFracturedRemnantIslandPotential(
        domainHorizontalMeters, float2(-900.0, 2260.0), 0.34, float2(185.0, 132.0), float2(1120.0, 920.0),
        float2(165.0, -90.0), float2(125.0, 92.0), float2(820.0, 680.0), 0.76, 1.55, fractureArticulation, 41117u);

    // 4. Solitary slender weathered pinnacle stepping off the far western promontory outside the western trench mouth.
    const float farWestPinnaclePotential = evaluateFracturedRemnantIslandPotential(
        domainHorizontalMeters, float2(-3580.0, 620.0), 0.74, float2(112.0, 82.0), float2(960.0, 780.0),
        float2(68.0, 48.0), float2(78.0, 62.0), float2(680.0, 560.0), 0.68, 1.68, fractureArticulation, 44449u);

    return evaluateSmoothMaximumZeroPreserving(southWestMonolithPotential, farWestPinnaclePotential, 0.08);
}

// Evaluates the East-parent outlier island stepping off the far eastern terraced margin as a native contribution into
// the down-dropped 4-to-6 tier eastern stratigraphic stack (completely off any southern line).
float evaluateEastParentOutlierPotential(float2 domainHorizontalMeters, float fractureArticulation) {
    // 3. Stepped multi-tier weathered eastern remnant off the far east terraced margin.
    return evaluateFracturedRemnantIslandPotential(
        domainHorizontalMeters, float2(3620.0, 760.0), -0.58, float2(215.0, 142.0), float2(1120.0, 880.0),
        float2(-135.0, 96.0), float2(138.0, 102.0), float2(820.0, 660.0), 0.66, 1.48, fractureArticulation, 43319u);
}

// Evaluates the slender dramatic pinnacle/spire + companion side-shoulder standing out in the open southern plain:
// narrow steep fractured crown (~240-290 m across) perched high atop a sweeping 32 deg strictly-concave debris skirt.
float evaluateSlenderSpirePairMeters(float2 domainHorizontalMeters, float fractureArticulation,
                                     float parentBlockTiltMeters, out float spireCliffBandOut) {
    spireCliffBandOut = 0.0;
    const float2 deltaCenterMeters = domainHorizontalMeters - float2(660.0, 3120.0);
    if (dot(deltaCenterMeters, deltaCenterMeters) > 1750.0 * 1750.0) {
        return 0.0;
    }

    // Compact inner axes + moderate outer skirt keep the spire crown slender and dramatic while avoiding any collar.
    const float mainSpirePotential = evaluateFracturedRemnantIslandPotential(
        domainHorizontalMeters, float2(560.0, 3180.0), -0.46, float2(66.0, 48.0), float2(820.0, 680.0),
        float2(-44.0, 32.0), float2(46.0, 36.0), float2(620.0, 520.0), 0.88, 1.55, fractureArticulation, 42223u);
    const float shoulderPotential = evaluateFracturedRemnantIslandPotential(
        domainHorizontalMeters, float2(860.0, 3010.0), -0.20, float2(52.0, 40.0), float2(620.0, 520.0),
        float2(28.0, -22.0), float2(38.0, 30.0), float2(460.0, 390.0), 0.78, 1.55, fractureArticulation, 42737u);

    float mainShaftBand = 0.0;
    float shoulderBand = 0.0;

    // Strictly concave pow(p / 0.72, 2.30) skirt stays strictly below the sheer shaft peak (zero smoothstep pillow).
    const float mainShaftMeters =
        evaluateBankedEscarpmentTierMeters(mainSpirePotential, 0.54, 0.70, 710.0, 0.44, mainShaftBand);
    const float mainPedimentMeters = 335.0 * pow(saturate(mainSpirePotential / 0.72), 2.30);
    const float mainSpireFullMeters =
        evaluateSmoothMaximumZeroPreserving(mainShaftMeters, mainPedimentMeters, 88.0);

    const float shoulderShaftMeters =
        evaluateBankedEscarpmentTierMeters(shoulderPotential, 0.48, 0.64, 465.0, 0.44, shoulderBand);
    const float shoulderPedimentMeters = 225.0 * pow(saturate(shoulderPotential / 0.66), 2.30);
    const float shoulderFullMeters =
        evaluateSmoothMaximumZeroPreserving(shoulderShaftMeters, shoulderPedimentMeters, 74.0);

    const float pairedSpireMeters =
        evaluateSmoothMaximumZeroPreserving(mainSpireFullMeters, shoulderFullMeters, 80.0);
    const float tiltWeight = smoothstep(55.0, 290.0, pairedSpireMeters);
    const float crownReliefMeters =
        (fractureArticulation - 0.50) * 20.0 * smoothstep(0.70, 0.86, max(mainSpirePotential, shoulderPotential));

    spireCliffBandOut = saturate(max(mainShaftBand, shoulderBand));
    return max(pairedSpireMeters + parentBlockTiltMeters * tiltWeight + crownReliefMeters, 0.0);
}
