// Regime 2: Faulted stepped tabular block massif — curved structural throw (~320 m), opposing rigid slab tilts, crisp
// flat-tilted hard-stone benches separated by clean smooth talus ramps, continuously fused branching trenches, and
// stepped outlier monoliths atop sweeping conical talus pedestals. Zero named geological entities.
#pragma once

#include "landform-sculpture/FoldedSlabMesoErosion.slang"
#include "landform-sculpture/FoldedSlabShapingPrimitives.slang"
#include "landform-sculpture/SteppedBlockRemnantPrimitives.slang"

float evaluateSteppedBlockBaseMeters(float2 domainHorizontalMeters, out float upperCliffBandOut,
                                     out float browGuardBandOut, out float trenchMaskOut, out float footprintMaskOut) {
    const float2 structuralWarpMeters = float2(
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00020 + float2(3.8, -1.9), 2u, 23117u),
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00020 + float2(-2.7, 4.6), 2u, 24421u)) * 390.0;
    const float2 warpedMeters = domainHorizontalMeters + structuralWarpMeters;

    // 1. Organically curved structural offset separating uplifted west monolith and down-dropped east stepped block.
    const float offsetMeanderMeters =
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00025 + float2(5.1, -2.3), 2u, 30113u) * 235.0;
    const float offsetCenterEastMeters =
        340.0 + 215.0 * sin(domainHorizontalMeters.y * 0.00050 + 0.34) -
        105.0 * cos(domainHorizontalMeters.y * 0.00092) + offsetMeanderMeters;
    const float structuralOffsetSignedMeters = domainHorizontalMeters.x - offsetCenterEastMeters;
    const float westCorridorRetention = 1.0 - smoothstep(-320.0, 150.0, structuralOffsetSignedMeters);
    const float eastCorridorRetention = smoothstep(-150.0, 320.0, structuralOffsetSignedMeters);

    // 2. Angular conjugate fracture sets sculpting straight blocky promontories and crisp stone-slab embayments.
    const float3 erodedBlockStructure = evaluateErodedRidgedMultifractal2D(
        warpedMeters + float2(-480.0, 360.0), 1.0 / 2550.0, 3u, 1.96, 0.48, 0.22, 0.62, 0.10, 0.42, 28111u);
    const float2 fractureAxisA = float2(warpedMeters.x * 0.84 + warpedMeters.y * 0.54,
                                        -warpedMeters.x * 0.54 + warpedMeters.y * 0.84);
    const float2 fractureAxisB = float2(warpedMeters.x * 0.36 - warpedMeters.y * 0.93,
                                        warpedMeters.x * 0.93 + warpedMeters.y * 0.36);
    const float angularBreakA =
        1.0 - evaluateBeveledAbsolute(
                  evaluateSimplexNoiseWithGradient2D(fractureAxisA * float2(0.00084, 0.00034), 29123u).x, 0.14);
    const float angularBreakB =
        1.0 - evaluateBeveledAbsolute(
                  evaluateSimplexNoiseWithGradient2D(fractureAxisB * float2(0.00080, 0.00032), 29873u).x, 0.14);
    const float angularBlockBreak = 0.52 * angularBreakA + 0.48 * angularBreakB;
    const float mesoFacetJoint =
        evaluateSimplexNoiseWithGradient2D(fractureAxisA * float2(0.00155, 0.00074) + float2(4.2, -1.7), 38219u).x *
            0.55 +
        evaluateSimplexNoiseWithGradient2D(fractureAxisB * float2(0.00145, 0.00070) + float2(-2.8, 3.4), 39443u).x *
            0.45;
    const float fractureArticulation = 0.32 * erodedBlockStructure.x + 0.68 * angularBlockBreak;
    const float westFractureScale = lerp(0.76, 1.18, fractureArticulation);
    const float eastFractureScale = lerp(0.86, 1.14, fractureArticulation);

    // 3. Angular conjugate-fractured multi-promontory footprints landing cleanly on flat-tilted hard stone tiers.
    const float westCoreLobe = evaluateAngularBlockLobeFootprint(
        domainHorizontalMeters, float2(-1920.0, -1380.0), 0.28, float2(1160.0, 930.0), float2(2680.0, 2240.0),
        560.0, 25111u);
    const float westSouthProwLobe = evaluateAngularBlockLobeFootprint(
        domainHorizontalMeters, float2(-960.0, 280.0), -0.34, float2(680.0, 510.0), float2(1820.0, 1540.0),
        460.0, 25741u);
    const float westWingLobe = evaluateAngularBlockLobeFootprint(
        domainHorizontalMeters, float2(-2760.0, -340.0), 0.56, float2(580.0, 460.0), float2(1620.0, 1460.0),
        440.0, 25933u);
    const float westFootprint = saturate(evaluateSmoothMaximumZeroPreserving(
        westCoreLobe, evaluateSmoothMaximumZeroPreserving(westSouthProwLobe * 0.96, westWingLobe * 0.88, 0.18),
        0.18)) * westCorridorRetention;

    const float eastCoreLobe = evaluateAngularBlockLobeFootprint(
        domainHorizontalMeters, float2(2360.0, -1580.0), -0.36, float2(1020.0, 880.0), float2(2340.0, 2060.0),
        480.0, 26107u);
    const float eastCentralSpurLobe = evaluateAngularBlockLobeFootprint(
        domainHorizontalMeters, float2(2460.0, -140.0), 0.24, float2(650.0, 490.0), float2(1540.0, 1360.0),
        380.0, 26681u);
    const float southEastTerraceLobe = evaluateAngularBlockLobeFootprint(
        domainHorizontalMeters, float2(1620.0, 960.0), -0.22, float2(600.0, 480.0), float2(1460.0, 1280.0),
        340.0, 27103u);
    const float eastFootprint = saturate(evaluateSmoothMaximumZeroPreserving(
        eastCoreLobe,
        evaluateSmoothMaximumZeroPreserving(eastCentralSpurLobe * 0.675, southEastTerraceLobe * 0.450, 0.14),
        0.16)) * eastCorridorRetention;

    // 4. Continuously fused branching trenches: tributaries join main trench centerlines at full depth (zero septum!).
    const float2 trenchSampleMeters = warpedMeters + float2(
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00044 + float2(-1.6, 2.9), 2u, 30403u),
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00044 + float2(4.2, -3.5), 2u, 31121u)) * 240.0;
    const float trenchWidthIrregularity = lerp(
        0.78, 1.30,
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00064 + float2(-3.4, 1.8), 2u, 31741u) * 0.5 + 0.5);
    const float mainOffsetHalfWidthMeters =
        lerp(260.0, 510.0, smoothstep(-3400.0, 2400.0, domainHorizontalMeters.y)) *
        lerp(0.84, 1.16, trenchWidthIrregularity * 0.5);
    const float mainOffsetTrenchCut =
        1.0 - smoothstep(mainOffsetHalfWidthMeters * 0.36, mainOffsetHalfWidthMeters * 1.54,
                         abs(structuralOffsetSignedMeters));
    const float westSideTrenchCut = evaluateIncisedBranchingTrenchCut(
        trenchSampleMeters, trenchWidthIrregularity, float2(-1520.0, -820.0), float2(-4150.0, 860.0),
        float2(-280.0, 140.0), float2(-2040.0, -1420.0), float2(-2840.0, 290.0), float2(-85.0, 35.0), 1.0);
    const float eastSideTrenchCut = evaluateIncisedBranchingTrenchCut(
        trenchSampleMeters, trenchWidthIrregularity, float2(2280.0, -1180.0), float2(820.0, 460.0),
        float2(215.0, -95.0), float2(2500.0, -110.0), float2(1300.0, -430.0), float2(75.0, -28.0), 1.0);
    const float combinedTrenchMask =
        saturate(max(mainOffsetTrenchCut, max(westSideTrenchCut * westCorridorRetention,
                                              eastSideTrenchCut * eastCorridorRetention)));

    // 5. Block-specific potentials unified with parent-aligned outlier terraces (clean flat-topped hard stone slabs).
    const float westDominance =
        exp(-dot(warpedMeters - float2(-1680.0, -860.0), warpedMeters - float2(-1680.0, -860.0)) *
            (1.0 / (2850.0 * 2850.0)));
    const float eastDominance =
        exp(-dot(warpedMeters - float2(2360.0, -1520.0), warpedMeters - float2(2360.0, -1520.0)) *
            (1.0 / (2900.0 * 2900.0)));
    const float westTrenchClearance = 1.0 - 0.99 * max(mainOffsetTrenchCut, westSideTrenchCut);
    const float eastTrenchClearance = 1.0 - 0.99 * max(mainOffsetTrenchCut, eastSideTrenchCut);
    const float westMainPotential =
        westFootprint * (0.64 + 0.38 * westDominance) * westFractureScale * westTrenchClearance;
    const float eastInteriorWeight = smoothstep(0.18, 0.52, eastFootprint);
    const float eastMainPotential =
        eastFootprint * lerp(0.84 + 0.20 * eastDominance, 1.04, eastInteriorWeight * 0.55) *
        lerp(eastFractureScale, 1.0, eastInteriorWeight * 0.72) * eastTrenchClearance;
    const float westOutlierPotential = evaluateWestParentOutlierPotential(domainHorizontalMeters, fractureArticulation);
    const float eastOutlierPotential = evaluateEastParentOutlierPotential(domainHorizontalMeters, fractureArticulation);
    const float westBasePotential =
        evaluateSmoothMaximumZeroPreserving(westMainPotential, westOutlierPotential, 0.08);
    const float eastBasePotential =
        evaluateSmoothMaximumZeroPreserving(eastMainPotential, eastOutlierPotential, 0.08);

    const float benchModulationPrimary =
        evaluateSimplexFractalNoise2D(fractureAxisA * 0.00040 + float2(2.1, -3.4), 2u, 33107u);
    const float benchModulationSecondary =
        evaluateSimplexFractalNoise2D(fractureAxisB * 0.00042 + float2(-4.3, 1.8), 2u, 34211u);
    const float alcoveEmbayments =
        evaluateSimplexNoiseWithGradient2D(warpedMeters * 0.00062 + float2(-2.2, 3.1), 36433u).x * 0.130 +
        evaluateSimplexNoiseWithGradient2D(warpedMeters * 0.00132 + float2(4.1, -3.4), 37619u).x * 0.056 +
        mesoFacetJoint * 0.048;
    const float westWallPilasterOffset =
        evaluateVerticalPilasterJointOffset(warpedMeters, fractureAxisA, fractureAxisB, westBasePotential, 0.14, 0.68);
    const float eastWallPilasterOffset =
        evaluateVerticalPilasterJointOffset(warpedMeters, fractureAxisA, fractureAxisB, eastBasePotential, 0.08, 0.86) *
        0.78 * (1.0 - smoothstep(0.10, 0.45, eastSideTrenchCut));
    const float strataPhaseShift =
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00038 + float2(1.4, -2.7), 2u, 38891u) * 1.35;
    const float talusBurialVariation = saturate(
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00050 + float2(-3.8, 2.1), 2u, 39113u) * 0.58 + 0.50);

    const float westPresenceMask = saturate(max(westFootprint, smoothstep(0.02, 0.30, westOutlierPotential)));
    const float eastPresenceMask = saturate(max(eastFootprint, smoothstep(0.02, 0.30, eastOutlierPotential)));
    const float westModulationEnvelope =
        westFootprint * westTrenchClearance + smoothstep(0.04, 0.34, westOutlierPotential) * 0.58 * (1.0 - westFootprint);
    const float eastModulationEnvelope =
        eastFootprint * eastTrenchClearance + smoothstep(0.04, 0.34, eastOutlierPotential) * 0.55 * (1.0 - eastFootprint);
    const float westernShelfSeparation = 1.0 - smoothstep(-2550.0, -1050.0, warpedMeters.x);
    const float easternHeadlandFlare =
        saturate(0.55 * smoothstep(-1550.0, 850.0, warpedMeters.y) + 0.45 * smoothstep(1250.0, 3150.0, warpedMeters.x));

    // 6. Distinct differential-resistance strata stacks per structural block with strictly monotonic modeled bedding.
    float westCliffBand = 0.0;
    float westBrowBand = 0.0;
    const float westSteppedMeters = evaluateWestBlockStratifiedStackMeters(
        westBasePotential, benchModulationPrimary, benchModulationSecondary,
        alcoveEmbayments + westWallPilasterOffset, westModulationEnvelope, westernShelfSeparation,
        talusBurialVariation, strataPhaseShift, westCliffBand, westBrowBand);
    float eastCliffBand = 0.0;
    float eastBrowBand = 0.0;
    const float eastSteppedMeters = evaluateEastBlockStratifiedStackMeters(
        eastBasePotential, angularBlockBreak, benchModulationPrimary, benchModulationSecondary,
        alcoveEmbayments + eastWallPilasterOffset, eastModulationEnvelope, easternHeadlandFlare, talusBurialVariation,
        strataPhaseShift, eastCliffBand, eastBrowBand);

    // 7. Distinct opposing rigid planar block tilts (~3.8 deg NW->SE west vs. ~4.2 deg NE->SW east).
    const float westTiltMeters = clamp(
        -0.056 * (domainHorizontalMeters.x + 1680.0) - 0.038 * (domainHorizontalMeters.y + 820.0), -155.0, 170.0);
    const float eastTiltMeters = clamp(
        0.062 * (domainHorizontalMeters.x - 2360.0) - 0.042 * (domainHorizontalMeters.y + 1080.0), -145.0, 160.0);
    const float westTiltedReliefMeters =
        max(westSteppedMeters + westTiltMeters * smoothstep(55.0, 360.0, westSteppedMeters), 0.0);
    const float eastTiltedReliefMeters =
        max(eastSteppedMeters + eastTiltMeters * smoothstep(55.0, 340.0, eastSteppedMeters), 0.0);

    // 8. Clean concave outer basal talus aprons banking smoothly against the western monolith base and eastern foot.
    const float westPedimentMeters =
        270.0 * lerp(0.58, 1.44, talusBurialVariation) *
        evaluateSafeLandformNonNegativePower(smoothstep(0.0, 0.50, westBasePotential), 1.95) *
        (1.0 - 0.96 * westSideTrenchCut * westFootprint) * smoothstep(0.02, 0.24, westPresenceMask);
    const float eastPedimentMeters =
        125.0 * lerp(0.76, 1.24, talusBurialVariation) *
        evaluateSafeLandformNonNegativePower(smoothstep(0.0, 0.34, eastBasePotential), 1.95) *
        (1.0 - 0.96 * eastSideTrenchCut * eastFootprint) * smoothstep(0.02, 0.24, eastPresenceMask);
    const float pairedBlocksMeters = evaluateSmoothMaximumZeroPreserving(
        evaluateSmoothMaximumZeroPreserving(westTiltedReliefMeters, westPedimentMeters, 78.0),
        evaluateSmoothMaximumZeroPreserving(eastTiltedReliefMeters, eastPedimentMeters, 58.0), 68.0);

    // 9. Standalone stepped outlier monoliths atop broad sweeping conical talus pedestals.
    float spireCliffBand = 0.0;
    float spireBrowBand = 0.0;
    const float spirePairMeters = evaluateSlenderSpirePairMeters(
        domainHorizontalMeters, fractureArticulation, eastTiltMeters, spireCliffBand, spireBrowBand);
    const float combinedReliefMeters =
        evaluateSmoothMaximumZeroPreserving(pairedBlocksMeters, spirePairMeters, 56.0);
    const float domainEdgeFeather =
        1.0 - smoothstep(4620.0, 4940.0, max(abs(domainHorizontalMeters.x), abs(domainHorizontalMeters.y)));

    upperCliffBandOut = saturate(max(max(westCliffBand, eastCliffBand), spireCliffBand));
    browGuardBandOut = saturate(max(max(westBrowBand, eastBrowBand), spireBrowBand));
    trenchMaskOut = combinedTrenchMask;
    footprintMaskOut = saturate(max(westPresenceMask, eastPresenceMask));
    return 48.0 + combinedReliefMeters * domainEdgeFeather;
}

void evaluateSteppedBlockEscarpments(float2 domainHorizontalMeters, out float elevationMetersOut,
                                     out float rockExposureOut, out float structuralSharpnessOut,
                                     out float incisionMaskOut, out float dipTangentOut) {
    float upperCliffBand = 0.0;
    float browGuardBand = 0.0;
    float trenchMask = 0.0;
    float footprintMask = 0.0;
    const float baseElevationMeters = evaluateSteppedBlockBaseMeters(
        domainHorizontalMeters, upperCliffBand, browGuardBand, trenchMask, footprintMask);

    const float probeStepMeters = 22.0;
    float unusedBand = 0.0;
    float unusedBrow = 0.0;
    float unusedTrench = 0.0;
    float unusedFootprint = 0.0;
    const float eastBaseMeters = evaluateSteppedBlockBaseMeters(
        domainHorizontalMeters + float2(probeStepMeters, 0.0), unusedBand, unusedBrow, unusedTrench, unusedFootprint);
    const float westBaseMeters = evaluateSteppedBlockBaseMeters(
        domainHorizontalMeters - float2(probeStepMeters, 0.0), unusedBand, unusedBrow, unusedTrench, unusedFootprint);
    const float southBaseMeters = evaluateSteppedBlockBaseMeters(
        domainHorizontalMeters + float2(0.0, probeStepMeters), unusedBand, unusedBrow, unusedTrench, unusedFootprint);
    const float northBaseMeters = evaluateSteppedBlockBaseMeters(
        domainHorizontalMeters - float2(0.0, probeStepMeters), unusedBand, unusedBrow, unusedTrench, unusedFootprint);

    const float2 baseGradient =
        float2(eastBaseMeters - westBaseMeters, southBaseMeters - northBaseMeters) / (2.0 * probeStepMeters);
    const float baseSlopeMagnitude = length(baseGradient);
    const float curvatureNormalized =
        (eastBaseMeters + westBaseMeters + southBaseMeters + northBaseMeters - 4.0 * baseElevationMeters) /
        probeStepMeters;
    // All strata ledges & vertical fracture pilasters are evaluated strictly monotonically inside the block & tower
    // potential fields above (zero subtractive cliff-foot moats, zero black terrace-bend creases, zero crown slits!).
    const float exposedWallMask =
        saturate(smoothstep(0.46, 0.84, baseSlopeMagnitude) * max(upperCliffBand, trenchMask * 0.65));

    elevationMetersOut = max(baseElevationMeters, 48.0);
    rockExposureOut = exposedWallMask;
    structuralSharpnessOut = saturate(max(
        exposedWallMask, max(browGuardBand * 0.96, smoothstep(0.14, 0.42, -curvatureNormalized) * footprintMask)));
    incisionMaskOut = saturate(trenchMask * smoothstep(0.32, 0.72, baseSlopeMagnitude));
    dipTangentOut = 0.14;
}
