// Regime 2: Stepped uplifted tabular block massif — independent per-tier fracture-displaced structural benches
// (variable bench widths that pinch out into sheer multi-tier faces in some sectors and widen into broad promontories
// in others, completely eliminating uniform concentric rings), clean monumental conjugate-fractured caprock rims with
// zero rim beads and zero horizontal slice seams, restrained monotonic concave wall recesses, incised meandering
// trenches, and silky concave 30-34 deg debris aprons. Strictly physical-geometric mechanisms — zero named entities.
#pragma once

#include "landform-sculpture/FoldedSlabShapingPrimitives.slang"

float evaluateSteppedEscarpmentRise(float potentialValue, float edgeLow, float edgeHigh) {
    return smoothstep(edgeLow, edgeHigh, potentialValue);
}

// Asymmetric fractured escarpment profile: crisp steep upper caprock wall whose lower half is banked seamlessly by
// a concave 30-34 deg debris apron skirt without any horizontal crease seam.
float evaluateBankedEscarpmentTierMeters(float tierPotential, float edgeLow, float edgeHigh, float tierHeightMeters,
                                         float apronFraction, out float upperCliffBandOut) {
    const float rawCliffRise = evaluateSteppedEscarpmentRise(tierPotential, edgeLow, edgeHigh);
    const float cliffWidth = max(edgeHigh - edgeLow, 0.04);
    const float apronReach = cliffWidth * 1.55;
    const float apronProgress = saturate((tierPotential - (edgeLow - apronReach)) / (apronReach + cliffWidth * 0.72));
    const float concaveApronMeters = tierHeightMeters * apronFraction * pow(apronProgress, 1.72);

    const float sheerWallMeters = tierHeightMeters * rawCliffRise;
    const float bankedTierMeters = evaluateSmoothMaximumZeroPreserving(sheerWallMeters, concaveApronMeters, 64.0);

    const float upperMask = smoothstep(0.28, 0.52, rawCliffRise) * (1.0 - smoothstep(0.76, 0.94, rawCliffRise));
    upperCliffBandOut = saturate(upperMask * 1.35);
    return bankedTierMeters;
}

float evaluateSteppedBlockBaseMeters(float2 domainHorizontalMeters, out float upperCliffBandOut,
                                     out float trenchMaskOut, out float footprintMaskOut) {
    const float2 structuralWarpMeters = float2(
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00020 + float2(3.8, -1.9), 2u, 23117u),
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00020 + float2(-2.7, 4.6), 2u, 24421u)) * 440.0;
    const float2 warpedMeters = domainHorizontalMeters + structuralWarpMeters;

    // 1. Asymmetric multi-block massif footprint (dominant west block + offset east bench + southern outlier).
    const float westBlockFootprint =
        evaluateOrganicRadialFootprint(domainHorizontalMeters, float2(-1150.0, -320.0), 760.0, 4180.0, 780.0, 25111u);
    const float eastBlockFootprint =
        evaluateOrganicRadialFootprint(domainHorizontalMeters, float2(1980.0, -780.0), 460.0, 3280.0, 720.0, 26107u);
    const float southOutlierFootprint =
        evaluateOrganicRadialFootprint(domainHorizontalMeters, float2(1180.0, 2180.0), 180.0, 2160.0, 520.0, 27103u);

    const float combinedFootprint = saturate(
        evaluateSmoothMaximumZeroPreserving(
            westBlockFootprint,
            evaluateSmoothMaximumZeroPreserving(eastBlockFootprint * 0.88, southOutlierFootprint * 0.58, 0.20),
            0.20));

    // 2. Conjugate fracture-articulated base potential + meso-scale angular joint breaks so escarpment walls read as
    //    crisp faceted rock promontories and recessed alcoves rather than smooth curved clay ribbons.
    const float3 erodedPlateauStructure = evaluateErodedRidgedMultifractal2D(
        warpedMeters + float2(-480.0, 360.0), 1.0 / 2850.0, 4u, 1.96, 0.50, 0.24, 0.58, 0.09, 0.42, 28111u);

    const float2 fractureAxisA = float2(warpedMeters.x * 0.84 + warpedMeters.y * 0.54,
                                        -warpedMeters.x * 0.54 + warpedMeters.y * 0.84);
    const float2 fractureAxisB = float2(warpedMeters.x * 0.36 - warpedMeters.y * 0.93,
                                        warpedMeters.x * 0.93 + warpedMeters.y * 0.36);
    const float angularBreakA =
        1.0 - evaluateBeveledAbsolute(
                  evaluateSimplexNoiseWithGradient2D(fractureAxisA * float2(0.00072, 0.00032), 29123u).x, 0.16);
    const float angularBreakB =
        1.0 - evaluateBeveledAbsolute(
                  evaluateSimplexNoiseWithGradient2D(fractureAxisB * float2(0.00068, 0.00030), 29873u).x, 0.16);
    const float mesoFacetJoint =
        evaluateSimplexNoiseWithGradient2D(fractureAxisA * float2(0.0021, 0.00095) + float2(4.2, -1.7), 38219u).x *
            0.55 +
        evaluateSimplexNoiseWithGradient2D(fractureAxisB * float2(0.0020, 0.00090) + float2(-2.8, 3.4), 39443u).x *
            0.45;
    const float fractureArticulation = 0.46 * erodedPlateauStructure.x + 0.28 * angularBreakA + 0.26 * angularBreakB;

    const float primaryBlockDominance =
        exp(-dot(warpedMeters - float2(-1260.0, -400.0), warpedMeters - float2(-1260.0, -400.0)) *
            (1.0 / (2650.0 * 2650.0)));
    const float eastBlockDominance =
        exp(-dot(warpedMeters - float2(2040.0, -880.0), warpedMeters - float2(2040.0, -880.0)) *
            (1.0 / (2380.0 * 2380.0)));

    float basePotential =
        combinedFootprint * (0.52 + 0.46 * max(primaryBlockDominance, eastBlockDominance * 0.90)) *
        lerp(0.62, 1.28, fractureArticulation);

    // 3. Organically meandering incised structural trenches slicing cleanly between and into plateau blocks.
    const float2 trenchWarp = float2(
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00044 + float2(-1.6, 2.9), 2u, 30113u),
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00044 + float2(4.2, -3.5), 2u, 31121u)) * 320.0;
    const float2 trenchSampleMeters = warpedMeters + trenchWarp;

    float mainTrenchProgress = 0.0;
    const float mainTrenchDistance = evaluateCurvedPathDistanceMeters(
        trenchSampleMeters, float2(380.0, -3550.0), float2(960.0, 4450.0), 520.0, -260.0, mainTrenchProgress);
    const float mainTrenchWidth = lerp(290.0, 580.0, smoothstep(0.0, 1.0, mainTrenchProgress));
    const float mainTrenchCut = 1.0 - smoothstep(mainTrenchWidth * 0.34, mainTrenchWidth * 1.48, mainTrenchDistance);

    float sideTrenchProgress = 0.0;
    const float sideTrenchDistance = evaluateCurvedPathDistanceMeters(
        trenchSampleMeters, float2(-1480.0, -140.0), float2(-4150.0, 1620.0), -260.0, 150.0, sideTrenchProgress);
    const float sideTrenchWidth = lerp(215.0, 460.0, smoothstep(0.0, 1.0, sideTrenchProgress));
    const float sideTrenchCut =
        (1.0 - smoothstep(sideTrenchWidth * 0.32, sideTrenchWidth * 1.42, sideTrenchDistance)) * 0.88;

    const float combinedTrenchMask = saturate(max(mainTrenchCut, sideTrenchCut));
    basePotential *= (1.0 - 0.86 * combinedTrenchMask);

    // Independent macro-scale bench-width perturbations and conjugate meso-facets per structural tier (preventing
    // enclosed caprock crater holes while articulating crisp blocky escarpment faces).
    const float benchModulationTier1 =
        evaluateSimplexFractalNoise2D(warpedMeters * 0.00042 + float2(2.1, -3.4), 2u, 33107u) * 0.13;
    const float benchModulationTier2 =
        evaluateSimplexFractalNoise2D(warpedMeters * 0.00046 + float2(-4.3, 1.8), 2u, 34211u) * 0.14;
    const float benchModulationTier3 =
        evaluateSimplexFractalNoise2D(warpedMeters * 0.00044 + float2(3.1, -1.9), 2u, 35317u) * 0.095;
    const float alcoveEmbayments =
        evaluateSimplexNoiseWithGradient2D(warpedMeters * 0.00072 + float2(-2.2, 3.1), 36433u).x * 0.075 +
        mesoFacetJoint * 0.036;

    const float trenchDampingFactor = 1.0 - 0.72 * combinedTrenchMask;
    const float tier1Potential =
        basePotential + (benchModulationTier1 + alcoveEmbayments * 0.85) * combinedFootprint * trenchDampingFactor;
    const float tier2Potential =
        basePotential + (benchModulationTier2 + alcoveEmbayments) * combinedFootprint * trenchDampingFactor;
    const float tier3Potential =
        basePotential + (benchModulationTier3 + alcoveEmbayments * 0.80) * combinedFootprint * trenchDampingFactor;

    // 4. Three asymmetric banked structural escarpment tiers: crisp caprock walls + seamless 30-34 deg debris aprons.
    float cliffBand1 = 0.0;
    float cliffBand2 = 0.0;
    float cliffBand3 = 0.0;
    const float tier1Meters = evaluateBankedEscarpmentTierMeters(tier1Potential, 0.21, 0.34, 380.0, 0.48, cliffBand1);
    const float tier2Meters = evaluateBankedEscarpmentTierMeters(tier2Potential, 0.43, 0.56, 460.0, 0.44, cliffBand2);
    const float tier3Meters = evaluateBankedEscarpmentTierMeters(tier3Potential, 0.65, 0.78, 440.0, 0.40, cliffBand3);

    const float steppedHeightMeters = tier1Meters + tier2Meters + tier3Meters;

    // Gentle structural dip across the blocks (~3 deg) + subtle broad caprock topography.
    const float regionalTiltMeters =
        (-domainHorizontalMeters.x * 0.030 - domainHorizontalMeters.y * 0.020) *
        smoothstep(0.20, 0.56, basePotential);
    const float uplandTopReliefMeters =
        (erodedPlateauStructure.x - 0.50) * 68.0 * smoothstep(0.22, 0.58, basePotential);

    // Sweeping outer concave pediment skirt merging the lowest block apron smoothly into the surrounding plain.
    const float outerPedimentMeters =
        340.0 * pow(saturate(tier1Potential / 0.36), 1.80) * (1.0 - 0.75 * combinedTrenchMask) *
        smoothstep(0.02, 0.24, combinedFootprint);

    const float combinedReliefMeters = evaluateSmoothMaximumZeroPreserving(
        max(steppedHeightMeters + regionalTiltMeters + uplandTopReliefMeters, 0.0), outerPedimentMeters, 66.0);

    upperCliffBandOut = saturate(max(cliffBand1, max(cliffBand2, cliffBand3)));
    trenchMaskOut = combinedTrenchMask;
    footprintMaskOut = combinedFootprint;
    return 48.0 + combinedReliefMeters;
}

void evaluateSteppedBlockEscarpments(float2 domainHorizontalMeters, out float elevationMetersOut,
                                     out float rockExposureOut, out float structuralSharpnessOut,
                                     out float incisionMaskOut, out float dipTangentOut) {
    float upperCliffBand = 0.0;
    float trenchMask = 0.0;
    float footprintMask = 0.0;
    const float baseElevationMeters =
        evaluateSteppedBlockBaseMeters(domainHorizontalMeters, upperCliffBand, trenchMask, footprintMask);

    const float probeStepMeters = 58.0;
    float unusedBand = 0.0;
    float unusedTrench = 0.0;
    float unusedFootprint = 0.0;
    const float eastBaseMeters = evaluateSteppedBlockBaseMeters(
        domainHorizontalMeters + float2(probeStepMeters, 0.0), unusedBand, unusedTrench, unusedFootprint);
    const float westBaseMeters = evaluateSteppedBlockBaseMeters(
        domainHorizontalMeters - float2(probeStepMeters, 0.0), unusedBand, unusedTrench, unusedFootprint);
    const float southBaseMeters = evaluateSteppedBlockBaseMeters(
        domainHorizontalMeters + float2(0.0, probeStepMeters), unusedBand, unusedTrench, unusedFootprint);
    const float northBaseMeters = evaluateSteppedBlockBaseMeters(
        domainHorizontalMeters - float2(0.0, probeStepMeters), unusedBand, unusedTrench, unusedFootprint);

    const float2 baseGradient =
        float2(eastBaseMeters - westBaseMeters, southBaseMeters - northBaseMeters) / (2.0 * probeStepMeters);
    const float baseSlopeMagnitude = length(baseGradient);
    const float curvatureNormalized =
        (eastBaseMeters + westBaseMeters + southBaseMeters + northBaseMeters - 4.0 * baseElevationMeters) /
        probeStepMeters;
    // Strictly taper all wall recesses to zero before reaching the convex caprock crown rims (zero rim beads).
    const float rimConvexityTaper = smoothstep(-0.18, 0.08, curvatureNormalized);

    // Broad, strictly monotonic concave mid-wall joint recesses carved cleanly inward with zero horizontal slice waves
    // and zero protruding pilaster beads along plateau crowns.
    const float wallRecessIncision =
        evaluateFlowAlignedConcaveChute2D(domainHorizontalMeters, baseGradient, 460.0, 1.90, 1.50, 32117u);
    const float steepCliffGate =
        smoothstep(0.46, 0.84, baseSlopeMagnitude) * max(upperCliffBand, trenchMask * 0.72) *
        smoothstep(150.0, 360.0, baseElevationMeters - 48.0) * rimConvexityTaper;
    const float wallRecessCutMeters = wallRecessIncision * 24.0 * steepCliffGate;

    const float finalElevationMeters = max(baseElevationMeters - wallRecessCutMeters, 48.0);
    const float exposedWallMask =
        saturate(smoothstep(0.40, 0.74, baseSlopeMagnitude) * max(upperCliffBand, trenchMask * 0.85));

    elevationMetersOut = finalElevationMeters;
    rockExposureOut = exposedWallMask;
    structuralSharpnessOut = saturate(exposedWallMask * 0.90);
    incisionMaskOut = saturate(trenchMask * smoothstep(0.28, 0.65, baseSlopeMagnitude));
    dipTangentOut = 0.14;
}
