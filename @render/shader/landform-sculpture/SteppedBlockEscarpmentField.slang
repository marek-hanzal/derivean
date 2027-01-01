// Regime 2: Faulted stepped tabular block massif — curved structural throw (~320 m), opposing block tilts, angular
// fracture-articulated multi-promontory blocks, irregular talus ramps banking unevenly against sheer rock bastions,
// and stepped outlier monolith spires. Strictly physical-geometric mechanisms — zero named entities.
#pragma once

#include "landform-sculpture/FoldedSlabMesoErosion.slang"
#include "landform-sculpture/FoldedSlabShapingPrimitives.slang"
#include "landform-sculpture/SteppedBlockRemnantPrimitives.slang"

float evaluateSteppedBlockBaseMeters(float2 domainHorizontalMeters, out float upperCliffBandOut,
                                     out float trenchMaskOut, out float footprintMaskOut) {
    const float2 structuralWarpMeters = float2(
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00022 + float2(3.8, -1.9), 2u, 23117u),
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00022 + float2(-2.7, 4.6), 2u, 24421u)) * 450.0;
    const float2 warpedMeters = domainHorizontalMeters + structuralWarpMeters;

    // 1. Organically curved structural discontinuity / offset line separating uplifted west & dropped east blocks.
    const float offsetMeanderMeters =
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00026 + float2(5.1, -2.3), 2u, 30113u) * 245.0;
    const float offsetCenterEastMeters =
        340.0 + 220.0 * sin(domainHorizontalMeters.y * 0.00050 + 0.34) -
        110.0 * cos(domainHorizontalMeters.y * 0.00092) + offsetMeanderMeters;
    const float structuralOffsetSignedMeters = domainHorizontalMeters.x - offsetCenterEastMeters;
    const float westCorridorRetention = 1.0 - smoothstep(-330.0, 140.0, structuralOffsetSignedMeters);
    const float eastCorridorRetention = smoothstep(-140.0, 330.0, structuralOffsetSignedMeters);

    // 2. Strong conjugate fracture articulation + angular joint breaks for crisp blocky promontories and embayments.
    const float3 erodedBlockStructure = evaluateErodedRidgedMultifractal2D(
        warpedMeters + float2(-480.0, 360.0), 1.0 / 2450.0, 4u, 1.98, 0.50, 0.20, 0.65, 0.11, 0.42, 28111u);
    const float2 fractureAxisA = float2(warpedMeters.x * 0.84 + warpedMeters.y * 0.54,
                                        -warpedMeters.x * 0.54 + warpedMeters.y * 0.84);
    const float2 fractureAxisB = float2(warpedMeters.x * 0.36 - warpedMeters.y * 0.93,
                                        warpedMeters.x * 0.93 + warpedMeters.y * 0.36);
    const float angularBreakA =
        1.0 - evaluateBeveledAbsolute(
                  evaluateSimplexNoiseWithGradient2D(fractureAxisA * float2(0.00084, 0.00036), 29123u).x, 0.14);
    const float angularBreakB =
        1.0 - evaluateBeveledAbsolute(
                  evaluateSimplexNoiseWithGradient2D(fractureAxisB * float2(0.00080, 0.00034), 29873u).x, 0.14);
    const float mesoFacetJoint =
        evaluateSimplexNoiseWithGradient2D(fractureAxisA * float2(0.00175, 0.00082) + float2(4.2, -1.7), 38219u).x *
            0.55 +
        evaluateSimplexNoiseWithGradient2D(fractureAxisB * float2(0.00165, 0.00078) + float2(-2.8, 3.4), 39443u).x *
            0.45;
    const float fractureArticulation = 0.38 * erodedBlockStructure.x + 0.32 * angularBreakA + 0.30 * angularBreakB;
    const float fracturePotentialScale = lerp(0.54, 1.32, fractureArticulation);

    // 3. Angular conjugate-fractured multi-promontory footprints (zero circular/oval symmetry, crisp amphitheater bays).
    const float westCoreLobe = evaluateAngularBlockLobeFootprint(
        domainHorizontalMeters, float2(-1920.0, -1380.0), 0.28, float2(1150.0, 920.0), float2(2680.0, 2240.0),
        620.0, 25111u);
    const float westSouthProwLobe = evaluateAngularBlockLobeFootprint(
        domainHorizontalMeters, float2(-960.0, 320.0), -0.34, float2(680.0, 520.0), float2(1840.0, 1580.0),
        520.0, 25741u);
    const float westWingLobe = evaluateAngularBlockLobeFootprint(
        domainHorizontalMeters, float2(-2760.0, -340.0), 0.56, float2(580.0, 460.0), float2(1620.0, 1460.0),
        480.0, 25933u);
    const float westFootprint = saturate(evaluateSmoothMaximumZeroPreserving(
        westCoreLobe, evaluateSmoothMaximumZeroPreserving(westSouthProwLobe * 0.96, westWingLobe * 0.86, 0.20),
        0.20)) * westCorridorRetention;

    const float eastCoreLobe = evaluateAngularBlockLobeFootprint(
        domainHorizontalMeters, float2(2360.0, -1660.0), -0.38, float2(920.0, 800.0), float2(2260.0, 1980.0),
        580.0, 26107u);
    const float eastCentralSpurLobe = evaluateAngularBlockLobeFootprint(
        domainHorizontalMeters, float2(2520.0, -240.0), 0.24, float2(560.0, 440.0), float2(1460.0, 1340.0),
        460.0, 26681u);
    const float southEastTerraceLobe = evaluateAngularBlockLobeFootprint(
        domainHorizontalMeters, float2(1620.0, 1020.0), -0.22, float2(510.0, 410.0), float2(1460.0, 1280.0),
        440.0, 27103u);
    const float eastFootprint = saturate(evaluateSmoothMaximumZeroPreserving(
        eastCoreLobe, evaluateSmoothMaximumZeroPreserving(eastCentralSpurLobe * 0.72, southEastTerraceLobe * 0.58, 0.20),
        0.20)) * eastCorridorRetention;

    // 4. Incised structural trenches: main curved offset trench + tapering irregular branching within-block trenches.
    const float2 trenchSampleMeters = warpedMeters + float2(
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00048 + float2(-1.6, 2.9), 2u, 30403u),
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00048 + float2(4.2, -3.5), 2u, 31121u)) * 310.0;
    const float trenchWidthIrregularity = lerp(
        0.64, 1.42,
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00072 + float2(-3.4, 1.8), 2u, 31741u) * 0.5 + 0.5);
    const float mainOffsetHalfWidthMeters =
        lerp(250.0, 520.0, smoothstep(-3400.0, 2400.0, domainHorizontalMeters.y)) *
        lerp(0.82, 1.18, trenchWidthIrregularity * 0.5);
    const float mainOffsetTrenchCut =
        1.0 - smoothstep(mainOffsetHalfWidthMeters * 0.34, mainOffsetHalfWidthMeters * 1.56,
                         abs(structuralOffsetSignedMeters));
    const float westSideTrenchCut = evaluateIncisedBranchingTrenchCut(
        trenchSampleMeters, trenchWidthIrregularity, float2(-1560.0, -780.0), float2(-4150.0, 860.0),
        float2(-320.0, 180.0), float2(-2020.0, -1480.0), float2(-2780.0, -120.0), float2(140.0, -70.0), 0.88);
    const float eastSideTrenchCut = evaluateIncisedBranchingTrenchCut(
        trenchSampleMeters, trenchWidthIrregularity, float2(2360.0, -1320.0), float2(860.0, 620.0),
        float2(260.0, -140.0), float2(2560.0, 220.0), float2(1580.0, 60.0), float2(-110.0, 60.0), 0.86);
    const float combinedTrenchMask =
        saturate(max(mainOffsetTrenchCut, max(westSideTrenchCut * westCorridorRetention,
                                              eastSideTrenchCut * eastCorridorRetention)));

    // 5. Block-specific potentials unified with parent-aligned standalone remnant islands (exact strata continuity).
    const float westDominance =
        exp(-dot(warpedMeters - float2(-1680.0, -860.0), warpedMeters - float2(-1680.0, -860.0)) *
            (1.0 / (2750.0 * 2750.0)));
    const float eastDominance =
        exp(-dot(warpedMeters - float2(2380.0, -1520.0), warpedMeters - float2(2380.0, -1520.0)) *
            (1.0 / (2420.0 * 2420.0)));
    const float westMainPotential =
        westFootprint * (0.58 + 0.44 * westDominance) * fracturePotentialScale *
        (1.0 - 0.88 * max(mainOffsetTrenchCut, westSideTrenchCut));
    const float eastMainPotential =
        eastFootprint * (0.48 + 0.54 * eastDominance) * fracturePotentialScale *
        (1.0 - 0.88 * max(mainOffsetTrenchCut, eastSideTrenchCut));
    const float westOutlierPotential = evaluateWestParentOutlierPotential(domainHorizontalMeters, fractureArticulation);
    const float eastOutlierPotential = evaluateEastParentOutlierPotential(domainHorizontalMeters, fractureArticulation);
    const float westBasePotential =
        evaluateSmoothMaximumZeroPreserving(westMainPotential, westOutlierPotential, 0.08);
    const float eastBasePotential =
        evaluateSmoothMaximumZeroPreserving(eastMainPotential, eastOutlierPotential, 0.08);

    const float benchModulationPrimary =
        evaluateSimplexFractalNoise2D(fractureAxisA * 0.00044 + float2(2.1, -3.4), 2u, 33107u);
    const float benchModulationSecondary =
        evaluateSimplexFractalNoise2D(fractureAxisB * 0.00046 + float2(-4.3, 1.8), 2u, 34211u);
    const float benchModulationTertiary =
        evaluateSimplexFractalNoise2D(warpedMeters * 0.00042 + float2(3.1, -1.9), 2u, 35317u);
    const float alcoveEmbayments =
        evaluateSimplexNoiseWithGradient2D(warpedMeters * 0.00068 + float2(-2.2, 3.1), 36433u).x * 0.165 +
        evaluateSimplexNoiseWithGradient2D(warpedMeters * 0.00148 + float2(4.1, -3.4), 37619u).x * 0.082 +
        mesoFacetJoint * 0.068;
    const float westWallPilasterOffset =
        evaluateVerticalPilasterJointOffset(warpedMeters, fractureAxisA, fractureAxisB, westBasePotential);
    const float talusBurialVariation = saturate(
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00065 + float2(-3.8, 2.1), 3u, 39113u) * 0.72 + 0.48);

    const float westPresenceMask = saturate(max(westFootprint, smoothstep(0.02, 0.30, westOutlierPotential)));
    const float eastPresenceMask = saturate(max(eastFootprint, smoothstep(0.02, 0.30, eastOutlierPotential)));
    const float westModulationEnvelope =
        westFootprint * (1.0 - 0.84 * max(mainOffsetTrenchCut, westSideTrenchCut)) +
        smoothstep(0.04, 0.34, westOutlierPotential) * 0.62 * (1.0 - westFootprint);
    const float eastModulationEnvelope =
        eastFootprint * (1.0 - 0.84 * max(mainOffsetTrenchCut, eastSideTrenchCut)) +
        smoothstep(0.04, 0.34, eastOutlierPotential) * 0.64 * (1.0 - eastFootprint);
    const float westernShelfSeparation = 1.0 - smoothstep(-2550.0, -1050.0, warpedMeters.x);
    const float easternHeadlandFlare =
        saturate(0.55 * smoothstep(-1350.0, 950.0, warpedMeters.y) + 0.45 * smoothstep(1350.0, 3250.0, warpedMeters.x));

    // 6. Distinct differential-resistance strata stacks per structural block (including unified outlier islands).
    float westCliffBand = 0.0;
    const float westSteppedMeters = evaluateWestBlockStratifiedStackMeters(
        westBasePotential, benchModulationPrimary, benchModulationSecondary,
        alcoveEmbayments + westWallPilasterOffset, westModulationEnvelope, westernShelfSeparation,
        talusBurialVariation, westCliffBand);
    float eastCliffBand = 0.0;
    const float eastSteppedMeters = evaluateEastBlockStratifiedStackMeters(
        eastBasePotential, benchModulationPrimary, benchModulationSecondary, benchModulationTertiary,
        alcoveEmbayments, eastModulationEnvelope, easternHeadlandFlare, talusBurialVariation, eastCliffBand);

    // 7. Distinct opposing gentle block tilts (~4.0 deg NW->SE on west block vs. ~4.5 deg NE->SW on east block).
    const float westTiltMeters = clamp(
        -0.058 * (domainHorizontalMeters.x + 1680.0) - 0.040 * (domainHorizontalMeters.y + 820.0), -160.0, 175.0);
    const float eastTiltMeters = clamp(
        0.066 * (domainHorizontalMeters.x - 2360.0) - 0.044 * (domainHorizontalMeters.y + 1080.0), -150.0, 165.0);
    const float westTiltedReliefMeters = max(
        westSteppedMeters + westTiltMeters * smoothstep(45.0, 390.0, westSteppedMeters) +
            (erodedBlockStructure.x - 0.50) * 48.0 * smoothstep(0.24, 0.56, westBasePotential),
        0.0);
    const float eastTiltedReliefMeters = max(
        eastSteppedMeters + eastTiltMeters * smoothstep(45.0, 370.0, eastSteppedMeters) +
            (erodedBlockStructure.x - 0.50) * 40.0 * smoothstep(0.22, 0.54, eastBasePotential),
        0.0);

    // 8. Dramatic asymmetric sweeping debris ramps climbing unevenly up collapsed cliff bays (300-540 m) while leaving
    //    jutting fractured rock prows exposed as raw vertical walls (breaks smooth uniform escarpment walls!).
    const float pedimentFanVariation = lerp(0.45, 1.85, talusBurialVariation);
    const float westPedimentMeters =
        310.0 * pedimentFanVariation * pow(smoothstep(0.0, 0.52, westBasePotential), 2.05) *
        (1.0 - 0.74 * westSideTrenchCut * westFootprint) * smoothstep(0.02, 0.24, westPresenceMask);
    const float eastPedimentMeters =
        245.0 * pedimentFanVariation * pow(smoothstep(0.0, 0.44, eastBasePotential), 2.05) *
        (1.0 - 0.74 * eastSideTrenchCut * eastFootprint) * smoothstep(0.02, 0.24, eastPresenceMask);
    const float pairedBlocksMeters = evaluateSmoothMaximumZeroPreserving(
        evaluateSmoothMaximumZeroPreserving(westTiltedReliefMeters, westPedimentMeters, 96.0),
        evaluateSmoothMaximumZeroPreserving(eastTiltedReliefMeters, eastPedimentMeters, 84.0), 76.0);

    // 9. Dramatic slender pinnacle/spire + companion side-shoulder standing forward in the open southern plain.
    float spireCliffBand = 0.0;
    const float spirePairMeters =
        evaluateSlenderSpirePairMeters(domainHorizontalMeters, fractureArticulation, eastTiltMeters, spireCliffBand);
    const float combinedReliefMeters =
        evaluateSmoothMaximumZeroPreserving(pairedBlocksMeters, spirePairMeters, 68.0);
    const float domainEdgeFeather =
        1.0 - smoothstep(4620.0, 4940.0, max(abs(domainHorizontalMeters.x), abs(domainHorizontalMeters.y)));

    upperCliffBandOut = saturate(max(max(westCliffBand, eastCliffBand), spireCliffBand));
    trenchMaskOut = combinedTrenchMask;
    footprintMaskOut = saturate(max(westPresenceMask, eastPresenceMask));
    return 48.0 + combinedReliefMeters * domainEdgeFeather;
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
    // Protect ONLY the sharp convex upper caprock rim (zero rim beads!) while allowing vertical fracture pilasters and
    // buttress facets across the full height of sheer rock walls; keep flat plateau benches & plain 100% crisp.
    const float caprockBrowGuard = 1.0 - smoothstep(0.42, 0.96, -curvatureNormalized);
    const float steepCliffGate = smoothstep(0.56, 1.05, baseSlopeMagnitude) * max(upperCliffBand, trenchMask * 0.60) *
                                 smoothstep(140.0, 320.0, baseElevationMeters - 48.0) * caprockBrowGuard;
    const float wallJointArticulationMeters = evaluateSteepWallJointArticulationMeters(
        domainHorizontalMeters, baseElevationMeters, baseGradient, steepCliffGate, 37117u) * 0.72;
    const float talusApronGate =
        smoothstep(0.24, 0.44, baseSlopeMagnitude) * (1.0 - smoothstep(0.72, 1.10, baseSlopeMagnitude)) *
        (1.0 - upperCliffBand * 0.85) * smoothstep(52.0, 165.0, baseElevationMeters - 48.0);
    const float talusMesoReliefMeters = evaluateSlopeModulatedMesoTurbulenceMeters(
        domainHorizontalMeters, baseGradient, 460.0, 3u, 0.56, 0.24, 0.68, 0.22, 0.44, 13.0, 38917u) * talusApronGate;
    const float finalElevationMeters =
        max(baseElevationMeters + wallJointArticulationMeters + talusMesoReliefMeters, 48.0);
    const float exposedWallMask =
        saturate(smoothstep(0.42, 0.78, baseSlopeMagnitude) * max(upperCliffBand, trenchMask * 0.85));

    elevationMetersOut = finalElevationMeters;
    rockExposureOut = exposedWallMask;
    structuralSharpnessOut = saturate(exposedWallMask * 0.92);
    incisionMaskOut = saturate(trenchMask * smoothstep(0.28, 0.65, baseSlopeMagnitude));
    dipTangentOut = 0.14;
}
