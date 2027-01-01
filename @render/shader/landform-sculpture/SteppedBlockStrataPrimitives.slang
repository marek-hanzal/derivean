// Differential-resistance escarpment tier stacks, angular fracture block envelopes, and tapering irregular branching
// incised trench helpers for Regime 2 stepped tabular block relief. Strictly physical-geometric mechanisms.
#pragma once

#include "landform-sculpture/FoldedSlabShapingPrimitives.slang"

// Smooth blocky superellipse norm (p = 3.0): flat-sided angular rock-slab footprint with C2-smooth beveled corners.
float evaluateBlockySuperellipseNorm(float2 localMeters, float2 semiAxesMeters) {
    const float2 normalized = abs(localMeters) / max(semiAxesMeters, float2(35.0, 35.0));
    const float powerSum = pow(normalized.x + 1.0e-5, 3.0) + pow(normalized.y + 1.0e-5, 3.0);
    return pow(powerSum, 1.0 / 3.0);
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
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00028 + float2(1.9, -2.7), 2u, seedSalt),
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00028 + float2(-3.1, 2.2), 2u, seedSalt ^ 0x5A17u)) *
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

// Tapering irregular branching incised trench cut eliminating uniform finger-slot geometry.
float evaluateIncisedBranchingTrenchCut(float2 trenchSampleMeters, float widthIrregularity, float2 mainStartMeters,
                                        float2 mainEndMeters, float2 mainArcsMeters, float2 branchStartMeters,
                                        float2 branchEndMeters, float2 branchArcsMeters, float maximumCutStrength) {
    float mainProgress = 0.0;
    const float mainDistance = evaluateCurvedPathDistanceMeters(
        trenchSampleMeters, mainStartMeters, mainEndMeters, mainArcsMeters.x, mainArcsMeters.y, mainProgress);
    const float mainWidth = lerp(95.0, 530.0, pow(mainProgress, 1.18)) * widthIrregularity;
    const float mainCut =
        (1.0 - smoothstep(mainWidth * 0.24, mainWidth * 1.58, mainDistance)) *
        smoothstep(0.0, 0.16, mainProgress) * maximumCutStrength;

    float branchProgress = 0.0;
    const float branchDistance = evaluateCurvedPathDistanceMeters(
        trenchSampleMeters, branchStartMeters, branchEndMeters, branchArcsMeters.x, branchArcsMeters.y, branchProgress);
    const float branchWidth = lerp(82.0, 280.0, pow(branchProgress, 1.15)) * widthIrregularity;
    const float branchCut =
        (1.0 - smoothstep(branchWidth * 0.24, branchWidth * 1.55, branchDistance)) *
        smoothstep(0.0, 0.20, branchProgress) * (maximumCutStrength * 0.80);
    return max(mainCut, branchCut);
}

// Asymmetric banked escarpment tier: crisp steep upper caprock wall backed seamlessly by a wide-blended (>= 58 m)
// concave 30-34 deg debris apron using C1-flat saturation so zero horizontal crease line forms across sheer walls.
float evaluateBankedEscarpmentTierMeters(float tierPotential, float edgeLow, float edgeHigh, float tierHeightMeters,
                                         float apronFraction, out float upperCliffBandOut) {
    const float rawCliffRise = smoothstep(edgeLow, edgeHigh, tierPotential);
    const float cliffWidth = max(edgeHigh - edgeLow, 0.048);
    const float apronReach = cliffWidth * 1.85;
    const float apronNormalized = saturate((tierPotential - (edgeLow - apronReach)) / (apronReach + cliffWidth * 0.88));
    const float apronConcave = pow(apronNormalized * apronNormalized * (3.0 - 2.0 * apronNormalized), 1.65);
    const float concaveApronMeters = tierHeightMeters * apronFraction * apronConcave;

    const float sheerWallMeters = tierHeightMeters * rawCliffRise;
    const float blendRadiusMeters = max(58.0, tierHeightMeters * 0.145);
    const float bankedTierMeters =
        evaluateSmoothMaximumZeroPreserving(sheerWallMeters, concaveApronMeters, blendRadiusMeters);

    const float upperMask = smoothstep(0.24, 0.48, rawCliffRise) * (1.0 - smoothstep(0.74, 0.92, rawCliffRise));
    upperCliffBandOut = saturate(upperMask * 1.35);
    return bankedTierMeters;
}

// Uplifted western block stack: colossal sheer upper monolith cliff (~780 m) above an asymmetrically buried basal
// bench (~340 m) with spatially varying talus burial (raw sheer headlands beside deeply banked debris ramps).
float evaluateWestBlockStratifiedStackMeters(float basePotential, float benchModulationPrimary,
                                             float benchModulationSecondary, float alcoveEmbayments,
                                             float modulationEnvelope, float westernShelfSeparation,
                                             float talusBurialVariation, out float upperCliffBandOut) {
    const float lowerPotential =
        basePotential + (benchModulationPrimary * 0.22 + alcoveEmbayments * 1.18) * modulationEnvelope;
    const float upperPotential =
        basePotential + (benchModulationSecondary * 0.165 + alcoveEmbayments * 1.32) * modulationEnvelope;
    const float shelfPotential =
        lerp(upperPotential,
             basePotential + (benchModulationPrimary * 0.15 + alcoveEmbayments * 1.15) * modulationEnvelope,
             westernShelfSeparation);

    float cliffBandBasal = 0.0;
    float cliffBandMiddle = 0.0;
    float cliffBandUpper = 0.0;

    // Non-uniform talus burial: collapsed sectors ramp high up walls (0.64) while jutting rock prows expose raw cliffs.
    const float basalApronFraction = lerp(0.22, 0.66, talusBurialVariation);
    const float upperApronFraction = lerp(0.18, 0.56, 1.0 - talusBurialVariation * 0.65);

    const float basalBenchMeters =
        evaluateBankedEscarpmentTierMeters(lowerPotential, 0.145, 0.245, 340.0, basalApronFraction, cliffBandBasal);

    const float middleEdgeLow = lerp(0.435, 0.305, westernShelfSeparation);
    const float middleEdgeHigh = lerp(0.575, 0.415, westernShelfSeparation);
    const float upperEdgeLow = lerp(0.435, 0.520, westernShelfSeparation);
    const float upperEdgeHigh = lerp(0.575, 0.655, westernShelfSeparation);

    const float middleTierMeters = evaluateBankedEscarpmentTierMeters(
        shelfPotential, middleEdgeLow, middleEdgeHigh, 230.0, lerp(0.20, 0.54, talusBurialVariation), cliffBandMiddle);
    const float upperTierMeters = evaluateBankedEscarpmentTierMeters(
        upperPotential, upperEdgeLow, upperEdgeHigh, 550.0, upperApronFraction, cliffBandUpper);

    upperCliffBandOut = saturate(max(cliffBandBasal, max(cliffBandMiddle, cliffBandUpper)));
    return basalBenchMeters + middleTierMeters + upperTierMeters;
}

// Down-dropped eastern block stack: 4 to 6 unequally thick beds with strong irregular fracture embayments and
// uneven collapsed talus ramps burying lower ledges asymmetrically while leaving angular headlands sheer.
float evaluateEastBlockStratifiedStackMeters(float basePotential, float benchModulationPrimary,
                                             float benchModulationSecondary, float benchModulationTertiary,
                                             float alcoveEmbayments, float modulationEnvelope,
                                             float easternHeadlandFlare, float talusBurialVariation,
                                             out float upperCliffBandOut) {
    const float potentialTier1 =
        basePotential + (benchModulationPrimary * 0.195 + alcoveEmbayments * 1.05) * modulationEnvelope;
    const float potentialTier2 =
        basePotential + (benchModulationSecondary * 0.205 + alcoveEmbayments * 1.18) * modulationEnvelope;
    const float potentialTier3 =
        basePotential + (benchModulationTertiary * 0.185 + alcoveEmbayments * 1.08) * modulationEnvelope;
    const float potentialTier4 =
        basePotential + (-benchModulationPrimary * 0.195 + alcoveEmbayments * 1.15) * modulationEnvelope;
    const float potentialTier5 =
        basePotential + (benchModulationSecondary * 0.165 + alcoveEmbayments * 1.02) * modulationEnvelope;
    const float potentialTier6 =
        basePotential + (-benchModulationTertiary * 0.155 + alcoveEmbayments * 1.08) * modulationEnvelope;

    float band1 = 0.0;
    float band2 = 0.0;
    float band3 = 0.0;
    float band4 = 0.0;
    float band5 = 0.0;
    float band6 = 0.0;

    const float tier3Shift = lerp(-0.085, 0.045, easternHeadlandFlare);
    const float tier5Shift = lerp(-0.075, 0.042, easternHeadlandFlare);
    const float lowRamp = lerp(0.22, 0.62, talusBurialVariation);
    const float highRamp = lerp(0.18, 0.52, 1.0 - talusBurialVariation * 0.55);

    const float tier1Meters = evaluateBankedEscarpmentTierMeters(potentialTier1, 0.070, 0.132, 125.0, lowRamp, band1);
    const float tier2Meters = evaluateBankedEscarpmentTierMeters(potentialTier2, 0.195, 0.275, 285.0, lowRamp, band2);
    const float tier3Meters = evaluateBankedEscarpmentTierMeters(
        potentialTier3, 0.360 + tier3Shift, 0.422 + tier3Shift, 92.0, highRamp, band3);
    const float tier4Meters = evaluateBankedEscarpmentTierMeters(potentialTier4, 0.495, 0.570, 195.0, highRamp, band4);
    const float tier5Meters = evaluateBankedEscarpmentTierMeters(
        potentialTier5, 0.655 + tier5Shift, 0.715 + tier5Shift, 82.0, highRamp, band5);
    const float tier6Meters = evaluateBankedEscarpmentTierMeters(potentialTier6, 0.775, 0.850, 165.0, highRamp, band6);

    const float lowerBand = max(band1, max(band2, band3));
    const float upperBand = max(band4, max(band5, band6));
    upperCliffBandOut = saturate(max(lowerBand, upperBand));
    return tier1Meters + tier2Meters + tier3Meters + tier4Meters + tier5Meters + tier6Meters;
}

// Clustered irregular vertical structural pilasters & recessed conjugate joint chimneys evaluated in horizontal
// potential space ONLY across the cliff-wall transition band (zero plateau dimples, zero rim beads, zero horizontal
// slice cuts, zero accordion pleats) so tall sheer walls show authentic jointed rock pilasters from rim to toe.
float evaluateVerticalPilasterJointOffset(float2 warpedMeters, float2 fractureAxisFirst, float2 fractureAxisSecond,
                                          float blockBasePotential) {
    const float wallZoneMask =
        smoothstep(0.18, 0.34, blockBasePotential) * (1.0 - smoothstep(0.62, 0.78, blockBasePotential));
    const float pilasterClusterMask = smoothstep(
        0.18, 0.76, evaluateSimplexFractalNoise2D(warpedMeters * 0.00095 + float2(3.6, -2.1), 2u, 39607u) * 0.5 + 0.5);
    const float verticalJointFissureFirst = 1.0 - evaluateBeveledAbsolute(
        evaluateSimplexNoiseWithGradient2D(fractureAxisFirst * float2(0.0034, 0.0014) + float2(-1.8, 2.9), 39727u).x,
        0.14);
    const float verticalJointFissureSecond = 1.0 - evaluateBeveledAbsolute(
        evaluateSimplexNoiseWithGradient2D(fractureAxisSecond * float2(0.0031, 0.0013) + float2(2.7, -3.1), 39821u).x,
        0.14);
    const float verticalPilasterBlock =
        evaluateSimplexNoiseWithGradient2D(fractureAxisFirst * float2(0.0026, 0.0011) + float2(4.3, 1.5), 39901u).x *
            0.55 +
        evaluateSimplexNoiseWithGradient2D(fractureAxisSecond * float2(0.0024, 0.0010) + float2(-3.5, -2.4), 39971u).x *
            0.45;
    return (verticalPilasterBlock * 0.050 -
            pow(saturate(max(verticalJointFissureFirst, verticalJointFissureSecond * 0.92)), 2.2) * 0.044) *
           lerp(0.42, 1.0, pilasterClusterMask) * wallZoneMask;
}
