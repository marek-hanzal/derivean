// Regime 0: High-relief asymmetric dendritic branching crest massif — fuses an unmistakable branching watershed
// divide skeleton (1 dominant primary massif + radiating asymmetric spurs + wide open central trough + subordinate
// offset massif + broad resting shoulder benches) with non-folding isotropic Simplex eroded multifractal, subtle
// macro tilted rock-slab buttresses, smooth Gaussian downhill chutes, and silky concave debris aprons.
// Strictly physical-geometric mechanisms — zero named geological entities, zero Voronoi, zero parallel belts.
#pragma once

#include "landform-sculpture/FoldedSlabShapingPrimitives.slang"

float evaluateDendriticTectonicFieldMeters(float2 domainHorizontalMeters, out float broadShoulderWeightOut,
                                           out float troughCorridorMaskOut, out float footprintMaskOut) {
    // Broad smooth organic warp curves every ridge arm and trough naturally without folding.
    const float2 macroWarpMeters = float2(
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00019 + float2(2.3, -1.7), 2u, 1103u),
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00019 + float2(-3.9, 2.5), 2u, 2311u)) * 540.0;
    const float2 warpedMeters = domainHorizontalMeters + macroWarpMeters;

    // 1. Dendritic branching divide skeleton: 1 dominant primary massif complex (west-central) with asymmetric
    //    radiating arms of varied lengths, azimuths, crest widths, and elevations tapering cleanly to 0.0 m.
    const float armWestSouthwest = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(-960.0, -360.0), float2(-4120.0, 1420.0), 460.0, 1480.0, 0.0, 860.0, 1140.0, 1180.0,
        1380.0, 0.07, 40.0, 1.66, 0.90);
    const float armNorthNorthwest = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(-960.0, -360.0), float2(-2620.0, -3980.0), -440.0, 1420.0, 0.0, 980.0, 1220.0, 780.0,
        1040.0, 0.07, 42.0, 1.68, 0.94);
    const float armSouthForeland = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(-960.0, -360.0), float2(-220.0, 3780.0), -480.0, 1260.0, 0.0, 1080.0, 1320.0, 880.0,
        1120.0, 0.26, 125.0, 1.74, 0.92);
    const float armHighColLink = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(-760.0, -460.0), float2(1820.0, -1180.0), -360.0, 1080.0, 940.0, 820.0, 860.0, 940.0,
        900.0, 0.22, 105.0, 1.76, 1.0);

    // Asymmetric branching sub-spurs forming varied tributary side-troughs and gentle organic footslopes.
    const float subSpurSouthWest = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(-2280.0, 480.0), float2(-2980.0, 3480.0), 320.0, 900.0, 0.0, 860.0, 1120.0, 900.0, 1140.0,
        0.24, 115.0, 1.80, 0.92);
    const float subSpurFarWest = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(-1820.0, -1820.0), float2(-4180.0, -2080.0), 280.0, 920.0, 0.0, 860.0, 1080.0, 820.0,
        1040.0, 0.22, 105.0, 1.78, 0.92);
    const float subSpurSouthFootslope = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(-960.0, 1620.0), float2(-2020.0, 3960.0), -220.0, 560.0, 0.0, 760.0, 980.0, 820.0,
        1040.0, 0.28, 130.0, 1.85, 0.95);

    float primarySkeletonMeters = evaluateSmoothMaximumZeroPreserving(armWestSouthwest, armNorthNorthwest, 165.0);
    primarySkeletonMeters = evaluateSmoothMaximumZeroPreserving(primarySkeletonMeters, armSouthForeland, 170.0);
    primarySkeletonMeters = evaluateSmoothMaximumZeroPreserving(primarySkeletonMeters, subSpurSouthWest, 150.0);
    primarySkeletonMeters = evaluateSmoothMaximumZeroPreserving(primarySkeletonMeters, subSpurFarWest, 150.0);
    primarySkeletonMeters = evaluateSmoothMaximumZeroPreserving(primarySkeletonMeters, subSpurSouthFootslope, 135.0);

    // 2. Subordinate offset east-northeast massif complex with radiating asymmetric arms.
    const float armEastSoutheast = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(2040.0, -1060.0), float2(4220.0, 1480.0), 380.0, 1180.0, 0.0, 960.0, 1220.0, 860.0,
        1080.0, 0.18, 82.0, 1.72, 0.94);
    const float armNorthNortheast = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(2040.0, -1060.0), float2(1420.0, -3980.0), 340.0, 1120.0, 0.0, 860.0, 1100.0, 940.0,
        1160.0, 0.16, 76.0, 1.72, 0.96);
    const float armEastTroughWall = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(2040.0, -1060.0), float2(2860.0, 2940.0), -340.0, 1020.0, 0.0, 820.0, 1080.0, 980.0,
        1200.0, 0.24, 105.0, 1.78, 0.98);
    const float subSpurNorthEastFootslope = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(2520.0, -1420.0), float2(4160.0, -2880.0), -240.0, 620.0, 0.0, 740.0, 960.0, 780.0,
        980.0, 0.26, 120.0, 1.84, 0.95);

    float secondarySkeletonMeters = evaluateSmoothMaximumZeroPreserving(armEastSoutheast, armNorthNortheast, 155.0);
    secondarySkeletonMeters = evaluateSmoothMaximumZeroPreserving(secondarySkeletonMeters, armEastTroughWall, 155.0);
    secondarySkeletonMeters =
        evaluateSmoothMaximumZeroPreserving(secondarySkeletonMeters, subSpurNorthEastFootslope, 130.0);

    // Unite primary and secondary branching skeletons with a lowered connecting saddle pass.
    float skeletonMeters = evaluateSmoothMaximumZeroPreserving(primarySkeletonMeters, secondarySkeletonMeters, 180.0);
    skeletonMeters = evaluateSmoothMaximumZeroPreserving(skeletonMeters, armHighColLink * 0.72, 160.0);

    // Wide open sweeping central-south trough staying cleanly open all the way out to the southeast plain.
    float mainTroughProgress = 0.0;
    const float mainTroughDistance = evaluateCurvedPathDistanceMeters(
        warpedMeters, float2(520.0, -1650.0), float2(1380.0, 4650.0), -520.0, 220.0, mainTroughProgress);
    const float mainTroughHalfWidth = lerp(480.0, 1320.0, smoothstep(0.0, 1.0, mainTroughProgress));
    const float passKeepWeight = exp(-pow(mainTroughProgress / 0.16, 2.0)) * 0.48;
    const float mainTroughCarve =
        (1.0 - smoothstep(mainTroughHalfWidth * 0.26, mainTroughHalfWidth * 1.25, mainTroughDistance)) *
        (1.0 - passKeepWeight);

    // Gentle safety feather only in the outermost 260 m strip (arms already taper to 0 before here).
    const float edgeDistance = max(abs(domainHorizontalMeters.x), abs(domainHorizontalMeters.y));
    const float outerSafetyMask = 1.0 - smoothstep(4620.0, 4960.0, edgeDistance);
    const float troughOpenedSkeletonMeters = skeletonMeters * (1.0 - 0.78 * mainTroughCarve) * outerSafetyMask;

    // 3. Spatially varying shoulder breadth: wide rounded shoulders on southern/mid spurs + crisp primary crests.
    const float primaryCoreFocus = exp(-dot(warpedMeters - float2(-960.0, -360.0), warpedMeters - float2(-960.0, -360.0)) *
                                       (1.0 / (1650.0 * 1650.0)));
    const float broadShoulderWeight = saturate(
        smoothstep(320.0, 860.0, max(armSouthForeland, subSpurSouthWest)) *
        (1.0 - smoothstep(0.42, 0.78, primaryCoreFocus)));

    // 4. Non-folding 4-octave isotropic Simplex eroded multifractal (2,650 m -> 340 m) with band-limited crests.
    const float adaptiveRidgeBevel = lerp(0.16, 0.44, broadShoulderWeight);
    const float adaptiveRidgeBlend = lerp(0.86, 0.44, broadShoulderWeight);
    const float3 erodedMassif = evaluateErodedRidgedMultifractal2D(
        warpedMeters + float2(620.0, -410.0), 1.0 / 2650.0, 4u, 1.94, 0.49, adaptiveRidgeBevel, adaptiveRidgeBlend,
        0.11, 0.68, 7417u);

    // Subtle macro tilted structural rock-plane modulation (~850 m wavelength) gives bold readable planar faces.
    const float tiltedSlabAxis = (warpedMeters.x * 0.78 + warpedMeters.y * 0.62) * 0.00105;
    const float tiltedSlabCross = (-warpedMeters.x * 0.62 + warpedMeters.y * 0.78) * 0.00055;
    const float macroSlabWave =
        evaluateSimplexNoiseWithGradient2D(float2(tiltedSlabAxis, tiltedSlabCross) + float2(2.1, -1.3), 9311u).x;
    const float asymmetricPlaneLift =
        (macroSlabWave + 0.25 * macroSlabWave * macroSlabWave) * 115.0 *
        smoothstep(480.0, 1150.0, troughOpenedSkeletonMeters) * (1.0 - 0.55 * broadShoulderWeight);

    const float reliefEnvelopeFactor = smoothstep(25.0, 480.0, troughOpenedSkeletonMeters);
    const float sculptedSkeletonMeters =
        troughOpenedSkeletonMeters * lerp(0.72, 1.24, erodedMassif.x) +
        asymmetricPlaneLift +
        300.0 * primaryCoreFocus * pow(saturate(erodedMassif.x), 1.15) * (1.0 - mainTroughCarve) * outerSafetyMask;

    // Gentle rolling outer footslopes feathering softly out around the branching spur noses.
    const float footslopeBand =
        smoothstep(14.0, 240.0, troughOpenedSkeletonMeters) *
        (1.0 - smoothstep(420.0, 940.0, troughOpenedSkeletonMeters));
    const float footslopeUndulationMeters =
        (evaluateSimplexFractalNoise2D(warpedMeters * 0.00052 + float2(4.1, -2.9), 3u, 8837u) * 0.5 + 0.5) * 125.0 *
        footslopeBand * outerSafetyMask;

    broadShoulderWeightOut = broadShoulderWeight;
    troughCorridorMaskOut = mainTroughCarve;
    footprintMaskOut = reliefEnvelopeFactor;
    return 48.0 + max(sculptedSkeletonMeters + footslopeUndulationMeters, 0.0);
}

void evaluateDendriticCrestMassif(float2 domainHorizontalMeters, out float elevationMetersOut,
                                  out float rockExposureOut, out float structuralSharpnessOut,
                                  out float incisionMaskOut, out float dipTangentOut) {
    float broadShoulderWeight = 0.0;
    float troughCorridorMask = 0.0;
    float footprintMask = 0.0;
    const float baseElevationMeters = evaluateDendriticTectonicFieldMeters(
        domainHorizontalMeters, broadShoulderWeight, troughCorridorMask, footprintMask);

    // Coarse analytical gradient drives restrained downhill erosion chutes and slope-gated rock faces.
    const float probeStepMeters = 52.0;
    float unusedShoulder = 0.0;
    float unusedTrough = 0.0;
    float unusedFootprint = 0.0;
    const float eastBaseMeters = evaluateDendriticTectonicFieldMeters(
        domainHorizontalMeters + float2(probeStepMeters, 0.0), unusedShoulder, unusedTrough, unusedFootprint);
    const float southBaseMeters = evaluateDendriticTectonicFieldMeters(
        domainHorizontalMeters + float2(0.0, probeStepMeters), unusedShoulder, unusedTrough, unusedFootprint);

    const float2 baseGradient =
        float2(eastBaseMeters - baseElevationMeters, southBaseMeters - baseElevationMeters) / probeStepMeters;
    const float baseSlopeMagnitude = length(baseGradient);

    // Broad sculptural downhill erosion chutes & hyperbolic-ridged rock buttress ribs (wavelengths ~480 m & ~250 m):
    // crisp carved stone ribs on steep headwalls (> 32 deg) while preserving the clean macro skyline silhouette.
    const float primaryChuteWave =
        evaluateDownhillGullyErosion2D(domainHorizontalMeters, baseGradient, 500.0, 6.2831853 / 480.0, 10111u);
    const float secondaryChuteWave =
        evaluateDownhillGullyErosion2D(domainHorizontalMeters, baseGradient, 260.0, 6.2831853 / 250.0, 11437u);
    const float ridgedButtressRib = 0.5 - evaluateBeveledAbsolute(primaryChuteWave, 0.22);

    const float baseReliefMeters = max(baseElevationMeters - 48.0, 0.0);
    const float crownProtection = 1.0 - 0.48 * smoothstep(1500.0, 1920.0, baseReliefMeters);
    const float erosionFlankGate = smoothstep(0.32, 0.64, baseSlopeMagnitude) *
                                   smoothstep(200.0, 580.0, baseReliefMeters) *
                                   (1.0 - 0.65 * broadShoulderWeight) * crownProtection *
                                   smoothstep(0.08, 0.35, footprintMask);
    const float steepHeadwallRibBoost = smoothstep(0.54, 0.88, baseSlopeMagnitude);

    const float chuteSculptMeters =
        (ridgedButtressRib * lerp(36.0, 52.0, steepHeadwallRibBoost) + secondaryChuteWave * 15.0) * erosionFlankGate;
    const float carvedBedrockMeters = max(baseElevationMeters + chuteSculptMeters, 48.0);

    // Silky-smooth concave angle-of-repose debris aprons rising gracefully out of the central trough and footslopes.
    const float apronReliefMeters =
        380.0 * smoothstep(80.0, 620.0, baseReliefMeters) *
        (1.0 - 0.40 * smoothstep(620.0, 1450.0, baseReliefMeters)) *
        (1.0 - 0.52 * troughCorridorMask) * footprintMask;
    const float finalReliefMeters =
        evaluateSmoothMaximumZeroPreserving(max(carvedBedrockMeters - 48.0, 0.0), apronReliefMeters, 60.0);
    const float finalElevationMeters = 48.0 + finalReliefMeters;

    const float rockExposure = saturate(
        smoothstep(0.30, 0.62, baseSlopeMagnitude) *
        smoothstep(-8.0, 68.0, (carvedBedrockMeters - 48.0) - apronReliefMeters) *
        smoothstep(210.0, 540.0, baseReliefMeters) * (1.0 - 0.45 * broadShoulderWeight));
    const float chuteIncisionMask =
        saturate((-primaryChuteWave * 0.65 - secondaryChuteWave * 0.35) * 0.5 + 0.5) * erosionFlankGate;
    const float dipVariation = evaluateSimplexNoiseWithGradient2D(domainHorizontalMeters * 0.00022, 12743u).x;

    elevationMetersOut = finalElevationMeters;
    rockExposureOut = rockExposure;
    structuralSharpnessOut = saturate(rockExposure * 0.85 + chuteIncisionMask * 0.30);
    incisionMaskOut = chuteIncisionMask;
    dipTangentOut = lerp(0.55, 0.88, dipVariation * 0.5 + 0.5);
}
