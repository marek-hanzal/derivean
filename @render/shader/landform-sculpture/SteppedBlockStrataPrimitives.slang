// Differential-resistance escarpment tier stacks, angular fracture block envelopes, and smooth branching incised
// trench helpers for Regime 2 stepped tabular block relief. Strictly physical-geometric mechanisms.
#pragma once

#include "landform-sculpture/FoldedSlabShapingPrimitives.slang"

// Smooth blocky superellipse norm (p = 3.4): flat-sided angular rock-slab footprint with C2-smooth beveled corners.
float evaluateBlockySuperellipseNorm(float2 localMeters, float2 semiAxesMeters) {
    const float2 normalized = abs(localMeters) / max(semiAxesMeters, float2(35.0, 35.0));
    const float powerSum = pow(normalized.x + 1.0e-5, 3.4) + pow(normalized.y + 1.0e-5, 3.4);
    return pow(powerSum, 1.0 / 3.4);
}

// Angular fracture-aligned block lobe envelope breaking circular/oval symmetry into straight joint-controlled walls.
float evaluateAngularBlockLobeFootprint(float2 domainHorizontalMeters, float2 centerMeters, float rotationRadians,
                                        float2 innerSemiAxesMeters, float2 outerSemiAxesMeters,
                                        float edgeWarpAmplitudeMeters, uint seedSalt) {
    const float2 deltaMeters = domainHorizontalMeters - centerMeters;
    const float cosineAngle = cos(rotationRadians);
    const float sineAngle = sin(rotationRadians);
    const float2 localMeters = float2(deltaMeters.x * cosineAngle + deltaMeters.y * sineAngle,
                                      -deltaMeters.x * sineAngle + deltaMeters.y * cosineAngle);

    const float2 warpOffsetMeters = float2(
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00026 + float2(1.9, -2.7), 2u, seedSalt),
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00026 + float2(-3.1, 2.2), 2u, seedSalt ^ 0x5A17u)) *
        edgeWarpAmplitudeMeters;
    const float2 warpedLocalMeters = localMeters + warpOffsetMeters;

    const float innerNorm = evaluateBlockySuperellipseNorm(warpedLocalMeters, innerSemiAxesMeters);
    const float outerNorm = evaluateBlockySuperellipseNorm(warpedLocalMeters, outerSemiAxesMeters);
    const float radialBlend = saturate((innerNorm - 1.0) / max(innerNorm / max(outerNorm, 1.0e-4) - 1.0, 0.25));
    const float angularMask = 1.0 - smoothstep(0.0, 1.0, radialBlend);

    const float edgeDistanceMeters = max(abs(domainHorizontalMeters.x), abs(domainHorizontalMeters.y));
    const float boundaryClamp = 1.0 - smoothstep(4620.0, 4940.0, edgeDistanceMeters);
    return angularMask * boundaryClamp;
}

// Smoothly fused branching incised trench cut: main and tributary channels converge at matching full cut depth via C2
// smooth maximum so zero septum wall, basal sill, pinched ridge, or staircase seam forms inside the confluence.
float evaluateIncisedBranchingTrenchCut(float2 trenchSampleMeters, float widthIrregularity, float2 mainStartMeters,
                                        float2 mainEndMeters, float2 mainArcsMeters, float2 branchStartMeters,
                                        float2 branchEndMeters, float2 branchArcsMeters, float maximumCutStrength) {
    float mainProgress = 0.0;
    const float mainDistance = evaluateCurvedPathDistanceMeters(
        trenchSampleMeters, mainStartMeters, mainEndMeters, mainArcsMeters.x, mainArcsMeters.y, mainProgress);
    const float mainWidth = lerp(178.0, 540.0, pow(mainProgress, 1.06)) * widthIrregularity;
    const float mainCut =
        (1.0 - smoothstep(mainWidth * 0.24, mainWidth * 1.72, mainDistance)) *
        smoothstep(0.0, 0.18, mainProgress) * maximumCutStrength;

    float branchProgress = 0.0;
    const float branchDistance = evaluateCurvedPathDistanceMeters(
        trenchSampleMeters, branchStartMeters, branchEndMeters, branchArcsMeters.x, branchArcsMeters.y, branchProgress);
    const float branchWidth = lerp(156.0, 375.0, pow(branchProgress, 1.05)) * widthIrregularity;
    const float branchDepthScale = lerp(0.95, 1.0, smoothstep(0.12, 0.64, branchProgress));
    const float branchCut =
        (1.0 - smoothstep(branchWidth * 0.24, branchWidth * 1.70, branchDistance)) *
        smoothstep(0.0, 0.18, branchProgress) * (maximumCutStrength * branchDepthScale);
    return saturate(evaluateSmoothMaximumZeroPreserving(mainCut, branchCut, 0.24));
}

// Asymmetric banked hard-stone escarpment tier: crisp ~66-72 deg rock wall transitioning through a strictly monotonic
// downward weathered rock-slab brow chamfer (zero upward overshoot/lip), backed by a smooth concave 30-34 deg talus
// ramp that clamps cleanly to zero on the flat plain (zero phantom outer-domain elevation sheet!).
float evaluateBankedEscarpmentTierMeters(float tierPotential, float edgeLow, float edgeHigh, float tierHeightMeters,
                                         float apronFraction, out float upperCliffBandOut, out float browGuardBandOut) {
    const float cliffWidth = max(edgeHigh - edgeLow, 0.065);
    const float normalizedPotential = saturate((tierPotential - edgeLow) / cliffWidth);
    // Strictly monotonic rational curve keeps the rock face crisp & steep while chamfering the upper brow smoothly.
    const float chamferedProgress = normalizedPotential / (normalizedPotential + (1.0 - normalizedPotential) * 0.76);
    const float rawCliffRise = smoothstep(0.0, 1.0, chamferedProgress);

    const float apronStart = max(edgeLow - cliffWidth * 2.05, 0.008);
    const float apronSpan = max(edgeLow + cliffWidth * 0.88 - apronStart, 0.045);
    const float apronNormalized = saturate((tierPotential - apronStart) / apronSpan);
    const float apronConcave = pow(apronNormalized * apronNormalized * (3.0 - 2.0 * apronNormalized), 1.65);
    const float concaveApronMeters = tierHeightMeters * apronFraction * apronConcave;

    const float sheerWallMeters = tierHeightMeters * rawCliffRise;
    const float blendRadiusMeters = max(54.0, tierHeightMeters * 0.165);
    const float bankedTierMeters =
        evaluateSmoothMaximumZeroPreserving(sheerWallMeters, concaveApronMeters, blendRadiusMeters);

    const float upperMask = smoothstep(0.22, 0.46, rawCliffRise) * (1.0 - smoothstep(0.76, 0.93, rawCliffRise));
    upperCliffBandOut = saturate(upperMask * 1.35);
    const float browEdgeLow = edgeLow + cliffWidth * 0.16;
    const float browEdgeHigh = edgeHigh + cliffWidth * 0.50;
    const float browRibbon =
        smoothstep(browEdgeLow, edgeLow + cliffWidth * 0.36, tierPotential) *
        (1.0 - smoothstep(edgeHigh + cliffWidth * 0.14, browEdgeHigh, tierPotential));
    browGuardBandOut = saturate(max(upperCliffBandOut, browRibbon));
    return bankedTierMeters;
}

// Uplifted western block stack: colossal sheer upper monolith cliff (~760 m) above an asymmetrically banked basal
// bench (~330 m) with naturally weathered caprock brows and clean concave talus ramps.
float evaluateWestBlockStratifiedStackMeters(float basePotential, float benchModulationPrimary,
                                             float benchModulationSecondary, float alcoveEmbayments,
                                             float modulationEnvelope, float westernShelfSeparation,
                                             float talusBurialVariation, out float upperCliffBandOut,
                                             out float browGuardBandOut) {
    const float lowerPotential =
        basePotential + (benchModulationPrimary * 0.14 + alcoveEmbayments * 0.88) * modulationEnvelope;
    const float upperPotential =
        basePotential + (benchModulationSecondary * 0.11 + alcoveEmbayments * 0.94) * modulationEnvelope;
    const float shelfPotential =
        lerp(upperPotential,
             basePotential + (benchModulationPrimary * 0.10 + alcoveEmbayments * 0.84) * modulationEnvelope,
             westernShelfSeparation);

    float cliffBandBasal = 0.0;
    float cliffBandMiddle = 0.0;
    float cliffBandUpper = 0.0;
    float browBasal = 0.0;
    float browMiddle = 0.0;
    float browUpper = 0.0;

    const float basalApronFraction = lerp(0.28, 0.58, talusBurialVariation);
    const float upperApronFraction = lerp(0.24, 0.50, 1.0 - talusBurialVariation * 0.55);

    const float basalBenchMeters = evaluateBankedEscarpmentTierMeters(
        lowerPotential, 0.145, 0.265, 330.0, basalApronFraction, cliffBandBasal, browBasal);

    const float middleEdgeLow = lerp(0.415, 0.295, westernShelfSeparation);
    const float middleEdgeHigh = lerp(0.580, 0.430, westernShelfSeparation);
    const float upperEdgeLow = lerp(0.415, 0.505, westernShelfSeparation);
    const float upperEdgeHigh = lerp(0.580, 0.660, westernShelfSeparation);

    const float middleTierMeters = evaluateBankedEscarpmentTierMeters(
        shelfPotential, middleEdgeLow, middleEdgeHigh, 230.0, lerp(0.24, 0.48, talusBurialVariation), cliffBandMiddle,
        browMiddle);
    const float upperTierMeters = evaluateBankedEscarpmentTierMeters(
        upperPotential, upperEdgeLow, upperEdgeHigh, 540.0, upperApronFraction, cliffBandUpper, browUpper);

    upperCliffBandOut = saturate(max(cliffBandBasal, max(cliffBandMiddle, cliffBandUpper)));
    browGuardBandOut = saturate(max(browBasal, max(browMiddle, browUpper)));
    return basalBenchMeters + middleTierMeters + upperTierMeters;
}

// Down-dropped eastern block stack: 4 bold, asymmetrically stepped hard-stone stratigraphic benches — stacked tightly
// along the northwest fault escarpment while fanning into broad angular flat-tilted stone terraces to the south and
// east (breaks concentric contour-ring uniformity while staying 100% crisp hard stone with zero wet-clay mud lumps).
float evaluateEastBlockStratifiedStackMeters(float basePotential, float angularBlockBreak, float benchModulationPrimary,
                                             float benchModulationSecondary, float alcoveEmbayments,
                                             float modulationEnvelope, float easternHeadlandFlare,
                                             float talusBurialVariation, out float upperCliffBandOut,
                                             out float browGuardBandOut) {
    // Conjugate straight fracture facets dominate step edges so benches break at angular rock joints, not round rings.
    const float sharedContour =
        basePotential + (alcoveEmbayments * 0.34 + (angularBlockBreak - 0.50) * 0.14) * modulationEnvelope;
    const float potentialTier1 = sharedContour + benchModulationPrimary * 0.036 * modulationEnvelope;
    const float potentialTier2 = sharedContour + benchModulationSecondary * 0.044 * modulationEnvelope;
    const float potentialTier3 = sharedContour - benchModulationPrimary * 0.040 * modulationEnvelope;
    const float potentialTier4 = sharedContour + benchModulationSecondary * 0.034 * modulationEnvelope;

    float band1 = 0.0;
    float band2 = 0.0;
    float band3 = 0.0;
    float band4 = 0.0;
    float brow1 = 0.0;
    float brow2 = 0.0;
    float brow3 = 0.0;
    float brow4 = 0.0;

    // Regional asymmetric shelf compression: tight dramatic stacked escarpment on the NW fault scarp (flare = 0),
    // opening into broad sweeping flat angular stone terraces across the south & east headlands (flare = 1).
    const float tier2EdgeLow = lerp(0.325, 0.235, easternHeadlandFlare);
    const float tier3EdgeLow = lerp(0.495, 0.525, easternHeadlandFlare);
    const float tier4EdgeLow = lerp(0.655, 0.745, easternHeadlandFlare);
    const float lowerTalusRamp = lerp(0.38, 0.52, talusBurialVariation);
    const float upperTalusRamp = lerp(0.32, 0.46, 1.0 - talusBurialVariation * 0.45);

    const float tier1Meters =
        evaluateBankedEscarpmentTierMeters(potentialTier1, 0.075, 0.190, 140.0, lowerTalusRamp, band1, brow1);
    const float tier2Meters = evaluateBankedEscarpmentTierMeters(
        potentialTier2, tier2EdgeLow, tier2EdgeLow + 0.125, 225.0, lowerTalusRamp, band2, brow2);
    const float tier3Meters = evaluateBankedEscarpmentTierMeters(
        potentialTier3, tier3EdgeLow, tier3EdgeLow + 0.125, 175.0, upperTalusRamp, band3, brow3);
    const float tier4Meters = evaluateBankedEscarpmentTierMeters(
        potentialTier4, tier4EdgeLow, tier4EdgeLow + 0.125, 215.0, upperTalusRamp, band4, brow4);

    upperCliffBandOut = saturate(max(max(band1, band2), max(band3, band4)));
    browGuardBandOut = saturate(max(max(brow1, brow2), max(brow3, brow4)));
    return tier1Meters + tier2Meters + tier3Meters + tier4Meters;
}

// Clustered irregular vertical structural pilasters & recessed conjugate joint chimneys evaluated in horizontal
// potential space ONLY across the mid cliff-wall band (zero rim blisters, zero plateau dimples, zero accordion pleats).
float evaluateVerticalPilasterJointOffset(float2 warpedMeters, float2 fractureAxisFirst, float2 fractureAxisSecond,
                                          float blockBasePotential) {
    const float wallZoneMask =
        smoothstep(0.24, 0.38, blockBasePotential) * (1.0 - smoothstep(0.54, 0.66, blockBasePotential));
    const float pilasterClusterMask = smoothstep(
        0.22, 0.78, evaluateSimplexFractalNoise2D(warpedMeters * 0.00088 + float2(3.6, -2.1), 2u, 39607u) * 0.5 + 0.5);
    const float verticalJointFissureFirst = 1.0 - evaluateBeveledAbsolute(
        evaluateSimplexNoiseWithGradient2D(fractureAxisFirst * float2(0.0028, 0.0012) + float2(-1.8, 2.9), 39727u).x,
        0.16);
    const float verticalJointFissureSecond = 1.0 - evaluateBeveledAbsolute(
        evaluateSimplexNoiseWithGradient2D(fractureAxisSecond * float2(0.0026, 0.0011) + float2(2.7, -3.1), 39821u).x,
        0.16);
    const float verticalPilasterBlock =
        evaluateSimplexNoiseWithGradient2D(fractureAxisFirst * float2(0.0022, 0.00095) + float2(4.3, 1.5), 39901u).x *
            0.55 +
        evaluateSimplexNoiseWithGradient2D(fractureAxisSecond * float2(0.0020, 0.00090) + float2(-3.5, -2.4), 39971u).x *
            0.45;
    return (verticalPilasterBlock * 0.032 -
            pow(saturate(max(verticalJointFissureFirst, verticalJointFissureSecond * 0.92)), 2.2) * 0.030) *
           lerp(0.40, 1.0, pilasterClusterMask) * wallZoneMask;
}
