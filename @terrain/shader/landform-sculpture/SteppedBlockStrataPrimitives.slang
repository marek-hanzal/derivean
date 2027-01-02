// Differential-resistance escarpment tier stacks, strictly monotonic modeled sedimentary strata bands & bedding
// ledges, angular fracture block envelopes, and smooth branching incised trench helpers for Regime 2 stepped tabular
// block relief. Strictly physical-geometric mechanisms, zero abbreviations, strictly <= 250 lines.
#pragma once

#include "landform-sculpture/FoldedSlabShapingPrimitives.slang"

// Smooth blocky superellipse norm (p = 3.6): flat-sided angular rock-slab footprint with crisp beveled fracture corners.
float evaluateBlockySuperellipseNorm(float2 localMeters, float2 semiAxesMeters) {
    const float2 normalized = abs(localMeters) / max(semiAxesMeters, float2(35.0, 35.0));
    const float powerSum = pow(normalized.x + 1.0e-5, 3.6) + pow(normalized.y + 1.0e-5, 3.6);
    return pow(powerSum, 1.0 / 3.6);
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
// smooth maximum with ample upper-headwall width so steep gorge walls never alias or cast sawtooth shadows.
float evaluateIncisedBranchingTrenchCut(float2 trenchSampleMeters, float widthIrregularity, float2 mainStartMeters,
                                        float2 mainEndMeters, float2 mainArcsMeters, float2 branchStartMeters,
                                        float2 branchEndMeters, float2 branchArcsMeters, float maximumCutStrength) {
    float mainProgress = 0.0;
    const float mainDistance = evaluateCurvedPathDistanceMeters(
        trenchSampleMeters, mainStartMeters, mainEndMeters, mainArcsMeters.x, mainArcsMeters.y, mainProgress);
    const float mainWidth =
        lerp(218.0, 545.0, evaluateSafeLandformNonNegativePower(mainProgress, 1.04)) * widthIrregularity;
    const float mainCut =
        (1.0 - smoothstep(mainWidth * 0.22, mainWidth * 1.82, mainDistance)) *
        smoothstep(0.0, 0.20, mainProgress) * maximumCutStrength;

    float branchProgress = 0.0;
    const float branchDistance = evaluateCurvedPathDistanceMeters(
        trenchSampleMeters, branchStartMeters, branchEndMeters, branchArcsMeters.x, branchArcsMeters.y, branchProgress);
    const float branchWidth =
        lerp(188.0, 390.0, evaluateSafeLandformNonNegativePower(branchProgress, 1.04)) * widthIrregularity;
    const float branchDepthScale = lerp(0.95, 1.0, smoothstep(0.12, 0.64, branchProgress));
    const float branchCut =
        (1.0 - smoothstep(branchWidth * 0.22, branchWidth * 1.80, branchDistance)) *
        smoothstep(0.0, 0.20, branchProgress) * (maximumCutStrength * branchDepthScale);
    return saturate(evaluateSmoothMaximumZeroPreserving(mainCut, branchCut, 0.26));
}

// Strictly monotonic stratified rock-riser profile: superimposes crisp projecting horizontal resistant sandstone
// bedding ledges & recessed softer strata notches onto a steep fractured rock face while guaranteeing df/dt > 0
// everywhere (ZERO bathtub rim overshoot, ZERO concave foot moat, 100% calm flat upper plateau tops!).
float evaluateMonotonicStratifiedWallRise(float normalizedPotential, float strataBandCount, float strataPhaseShift,
                                          float strataProminence) {
    const float clampedProgress = saturate(normalizedPotential);
    const float rockBreakProgress = clampedProgress / (clampedProgress + (1.0 - clampedProgress) * 0.44);
    const float baseRise = smoothstep(0.0, 1.0, rockBreakProgress);

    // Build crisp multi-band horizontal rock ledges directly via strictly monotonic stepped bedding transfer so every
    // projecting sandstone stratum spans 3-5 heightfield texels horizontally and catches bright raking Clay sunlight!
    const float primaryCycles = max(strataBandCount, 1.5);
    const float scaledPhase = baseRise * primaryCycles + strataPhaseShift * 0.12;
    const float bandIndex = floor(scaledPhase);
    const float bandFraction = scaledPhase - bandIndex;
    // Asymmetric stepped cliff-and-ledge transfer inside each stratigraphic bed (strictly monotonic!).
    const float steppedBandFraction = smoothstep(0.0, 1.0, smoothstep(0.0, 1.0, bandFraction));
    const float steppedRise = saturate((bandIndex + steppedBandFraction - strataPhaseShift * 0.12) / primaryCycles);

    const float wallInteriorEnvelope =
        evaluateSafeLandformNonNegativePower(saturate(sin(baseRise * 3.14159265)), 0.65);
    const float ledgeBlend = clamp(strataProminence * 0.72, 0.0, 0.68) * wallInteriorEnvelope;
    const float fineHarmonicPhase = baseRise * (primaryCycles * 2.0) * 6.28318530 - strataPhaseShift;
    const float fineNotch = -0.18 * clamp(strataProminence, 0.0, 1.0) * sin(fineHarmonicPhase) /
                            (primaryCycles * 2.0 * 6.28318530) * wallInteriorEnvelope;
    return saturate(lerp(baseRise, steppedRise, ledgeBlend) + fineNotch);
}

// Asymmetric banked hard-stone escarpment tier: crisp fractured stratified rock wall transitioning smoothly into a
// concave talus ramp at the foot (zero hairline crease in terrace bends, zero upward rim lip on flat upper benches).
float evaluateBankedEscarpmentTierMeters(float tierPotential, float edgeLow, float edgeHigh, float tierHeightMeters,
                                         float apronFraction, float strataBandCount, float strataPhaseShift,
                                         float strataProminence, out float upperCliffBandOut,
                                         out float browGuardBandOut) {
    const float cliffWidth = max(edgeHigh - edgeLow, 0.062);
    const float normalizedPotential = saturate((tierPotential - edgeLow) / cliffWidth);
    const float stratifiedWallRise = evaluateMonotonicStratifiedWallRise(
        normalizedPotential, strataBandCount, strataPhaseShift, strataProminence);

    const float apronStart = max(edgeLow - cliffWidth * 1.95, 0.008);
    const float apronSpan = max(edgeLow + cliffWidth * 0.85 - apronStart, 0.045);
    const float apronNormalized = saturate((tierPotential - apronStart) / apronSpan);
    const float apronConcave =
        evaluateSafeLandformNonNegativePower(apronNormalized * apronNormalized * (3.0 - 2.0 * apronNormalized), 1.62);
    const float concaveApronMeters = tierHeightMeters * apronFraction * apronConcave;

    const float sheerWallMeters = tierHeightMeters * stratifiedWallRise;
    // Generous concave inner-bend blend prevents hair-thin black AO/shadow creases at terrace feet while keeping upper
    // fractured rock ledges & caprock brows sharp and crisp.
    const float blendRadiusMeters = max(46.0, tierHeightMeters * 0.16);
    const float bankedTierMeters =
        evaluateSmoothMaximumZeroPreserving(sheerWallMeters, concaveApronMeters, blendRadiusMeters);

    const float upperMask =
        smoothstep(0.22, 0.46, stratifiedWallRise) * (1.0 - smoothstep(0.76, 0.94, stratifiedWallRise));
    upperCliffBandOut = saturate(upperMask * 1.35);
    const float browEdgeLow = edgeLow + cliffWidth * 0.16;
    const float browEdgeHigh = edgeHigh + cliffWidth * 0.48;
    const float browRibbon =
        smoothstep(browEdgeLow, edgeLow + cliffWidth * 0.36, tierPotential) *
        (1.0 - smoothstep(edgeHigh + cliffWidth * 0.14, browEdgeHigh, tierPotential));
    browGuardBandOut = saturate(max(upperCliffBandOut, browRibbon));
    return bankedTierMeters;
}

// Uplifted western block stack: colossal sheer stratified monolith cliff (~760 m) above an asymmetrically banked
// basal bench (~330 m) with crisp modeled longitudinal sandstone strata bands & clean concave talus ramps.
float evaluateWestBlockStratifiedStackMeters(float basePotential, float benchModulationPrimary,
                                             float benchModulationSecondary, float alcoveEmbayments,
                                             float modulationEnvelope, float westernShelfSeparation,
                                             float talusBurialVariation, float strataPhaseShift,
                                             out float upperCliffBandOut, out float browGuardBandOut) {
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

    const float basalApronFraction = lerp(0.24, 0.50, talusBurialVariation);
    const float upperApronFraction = lerp(0.20, 0.42, 1.0 - talusBurialVariation * 0.55);

    const float basalBenchMeters = evaluateBankedEscarpmentTierMeters(
        lowerPotential, 0.152, 0.242, 330.0, basalApronFraction, 2.5, strataPhaseShift, 0.82, cliffBandBasal,
        browBasal);

    const float middleEdgeLow = lerp(0.422, 0.304, westernShelfSeparation);
    const float middleEdgeHigh = lerp(0.542, 0.408, westernShelfSeparation);
    const float upperEdgeLow = lerp(0.422, 0.512, westernShelfSeparation);
    const float upperEdgeHigh = lerp(0.542, 0.626, westernShelfSeparation);

    const float middleTierMeters = evaluateBankedEscarpmentTierMeters(
        shelfPotential, middleEdgeLow, middleEdgeHigh, 230.0, lerp(0.18, 0.36, talusBurialVariation), 2.0,
        strataPhaseShift * 0.8 + 1.1, 0.80, cliffBandMiddle, browMiddle);
    const float upperTierMeters = evaluateBankedEscarpmentTierMeters(
        upperPotential, upperEdgeLow, upperEdgeHigh, 540.0, upperApronFraction, 4.0, strataPhaseShift * 1.15 - 0.7,
        0.85, cliffBandUpper, browUpper);

    upperCliffBandOut = saturate(max(cliffBandBasal, max(cliffBandMiddle, cliffBandUpper)));
    browGuardBandOut = saturate(max(browBasal, max(browMiddle, browUpper)));
    return basalBenchMeters + middleTierMeters + upperTierMeters;
}

// Down-dropped eastern block stack: 4 bold, asymmetrically stepped hard-stone stratigraphic benches with crisp
// fractured bench lips, modeled bedding ledges, and smooth terrace-to-riser inner bends (zero soapy rounding, zero
// black crease hairlines!).
float evaluateEastBlockStratifiedStackMeters(float basePotential, float angularBlockBreak, float benchModulationPrimary,
                                             float benchModulationSecondary, float alcoveEmbayments,
                                             float modulationEnvelope, float easternHeadlandFlare,
                                             float talusBurialVariation, float strataPhaseShift,
                                             out float upperCliffBandOut, out float browGuardBandOut) {
    const float sharedContour =
        basePotential + (alcoveEmbayments * 0.38 + (angularBlockBreak - 0.50) * 0.16) * modulationEnvelope;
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

    const float tier2EdgeLow = lerp(0.330, 0.246, easternHeadlandFlare);
    const float tier3EdgeLow = lerp(0.502, 0.530, easternHeadlandFlare);
    const float tier4EdgeLow = lerp(0.664, 0.746, easternHeadlandFlare);
    const float lowerTalusRamp = lerp(0.20, 0.32, talusBurialVariation);
    const float upperTalusRamp = lerp(0.18, 0.28, 1.0 - talusBurialVariation * 0.45);

    const float tier1Meters = evaluateBankedEscarpmentTierMeters(
        potentialTier1, 0.080, 0.172, 140.0, lowerTalusRamp, 2.0, strataPhaseShift, 0.84, band1, brow1);
    const float tier2Meters = evaluateBankedEscarpmentTierMeters(
        potentialTier2, tier2EdgeLow, tier2EdgeLow + 0.102, 225.0, lowerTalusRamp, 3.0, strataPhaseShift + 0.9, 0.92,
        band2, brow2);
    const float tier3Meters = evaluateBankedEscarpmentTierMeters(
        potentialTier3, tier3EdgeLow, tier3EdgeLow + 0.098, 175.0, upperTalusRamp, 2.5, strataPhaseShift - 0.6, 0.90,
        band3, brow3);
    const float tier4Meters = evaluateBankedEscarpmentTierMeters(
        potentialTier4, tier4EdgeLow, tier4EdgeLow + 0.100, 215.0, upperTalusRamp, 3.0, strataPhaseShift + 1.5, 0.92,
        band4, brow4);

    upperCliffBandOut = saturate(max(max(band1, band2), max(band3, band4)));
    browGuardBandOut = saturate(max(max(brow1, brow2), max(brow3, brow4)));
    return tier1Meters + tier2Meters + tier3Meters + tier4Meters;
}

// Clustered irregular vertical structural pilasters & recessed conjugate joint chimneys evaluated strictly in
// horizontal potential space across escarpment walls (zero plateau dimples, zero cliff-foot moats!).
float evaluateVerticalPilasterJointOffset(float2 warpedMeters, float2 fractureAxisFirst, float2 fractureAxisSecond,
                                          float blockBasePotential, float wallGateLow, float wallGateHigh) {
    const float wallZoneMask = smoothstep(wallGateLow, wallGateLow + 0.10, blockBasePotential) *
                               (1.0 - smoothstep(wallGateHigh - 0.10, wallGateHigh, blockBasePotential));
    const float pilasterClusterMask = smoothstep(
        0.20, 0.78, evaluateSimplexFractalNoise2D(warpedMeters * 0.00088 + float2(3.6, -2.1), 2u, 39607u) * 0.5 + 0.5);
    const float verticalJointFissureFirst = 1.0 - evaluateBeveledAbsolute(
        evaluateSimplexNoiseWithGradient2D(fractureAxisFirst * float2(0.0030, 0.0013) + float2(-1.8, 2.9), 39727u).x,
        0.14);
    const float verticalJointFissureSecond = 1.0 - evaluateBeveledAbsolute(
        evaluateSimplexNoiseWithGradient2D(fractureAxisSecond * float2(0.0028, 0.0012) + float2(2.7, -3.1), 39821u).x,
        0.14);
    const float verticalPilasterBlock =
        evaluateSimplexNoiseWithGradient2D(fractureAxisFirst * float2(0.0024, 0.00105) + float2(4.3, 1.5), 39901u).x *
            0.55 +
        evaluateSimplexNoiseWithGradient2D(fractureAxisSecond * float2(0.0022, 0.00100) + float2(-3.5, -2.4), 39971u).x *
            0.45;
    return (verticalPilasterBlock * 0.042 -
            pow(saturate(max(verticalJointFissureFirst, verticalJointFissureSecond * 0.92)), 2.0) * 0.038) *
           lerp(0.38, 1.0, pilasterClusterMask) * wallZoneMask;
}
