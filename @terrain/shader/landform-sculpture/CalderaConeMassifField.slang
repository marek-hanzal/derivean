// Regime 3: Collapsed summit caldera & concave-up stratocone massif (10x10 km pure clay sculpture) — slightly
// elliptical asymmetric primary edifice rising via 8-14 deg coalescing ring-plain aprons to 26-33 deg upper flanks,
// off-center 5-arc scalloped summit collapse basin with craggy NW crown & rugged SE breach amphitheater, terraced
// 44-52 deg buttressed inner headwalls & scree cones, offset resurgent inner cone with radial rills & basal apron,
// 13 bold irregular Y-branching radial barrancos & sharp planeze ribs, 2 bold parasitic flank cones, and 3 broad
// ragged multi-lobed hummocky flow-apron fans feathering cleanly inside +-4650 m. Strictly physical-geometric laws.
#pragma once

#include "landform-sculpture/CalderaConeFlankPrimitives.slang"
#include "landform-sculpture/FoldedSlabMesoErosion.slang"

float evaluateCalderaConeMacroMeters(float2 domainHorizontalMeters, out float basinRadiusOut,
                                     out float innerHeadwallMaskOut, out float rimProtectionMaskOut,
                                     out float barrancoMaskOut, out float flowProtectionOut,
                                     out float outerSafetyMaskOut) {
    static const float2 edificeCenterMeters = float2(-220.0, -200.0);
    static const float2 basinCenterMeters = float2(-90.0, -90.0);

    // 1. Slightly elliptical, organically asymmetric concave-up primary edifice feathering cleanly inside +-4600 m.
    const float2 footprintWarpMeters = float2(
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00024 + float2(1.9, -2.8), 2u, 60107u),
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00024 + float2(-3.4, 2.2), 2u, 61211u)) * 340.0;
    const float2 edificeRelativeMeters = (domainHorizontalMeters - edificeCenterMeters) + footprintWarpMeters;
    const float edificeNorm = evaluateRotatedEllipseNorm(edificeRelativeMeters, float2(4160.0, 3760.0), -0.34);

    static const float apexRounding = 0.145;
    static const float apexNormalization = 1.0 / (sqrt(1.0 + apexRounding * apexRounding) - apexRounding);
    const float roundedRadial =
        saturate((sqrt(edificeNorm * edificeNorm + apexRounding * apexRounding) - apexRounding) * apexNormalization);
    const float coneConcaveFactor = evaluateSafeLandformNonNegativePower(saturate(1.0 - roundedRadial), 2.18);

    // Dramatic NW crown prominence + jagged angular rim crags & saddles (zero smooth bowl lip, zero periodic rings!).
    const float2 northWestAxisUnit = float2(-0.74, -0.67);
    const float northWestBias =
        clamp(dot(domainHorizontalMeters - basinCenterMeters, northWestAxisUnit) / 1380.0, -1.0, 1.0);
    const float crownOffsetNormalized = (edificeNorm - 0.22) / 0.24;
    const float upperCrownBand = exp(-(crownOffsetNormalized * crownOffsetNormalized));
    const float rimPeakMacro =
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00130 + float2(2.7, -3.9), 2u, 62303u) * 124.0;
    const float rimPeakCrags =
        evaluateSimplexNoiseWithGradient2D(domainHorizontalMeters * 0.0034 + float2(-3.2, 1.8), 62819u).x * 48.0;
    const float primaryEdificeReliefMeters =
        max((1845.0 + 165.0 * northWestBias * upperCrownBand) * coneConcaveFactor +
                (rimPeakMacro + rimPeakCrags) * upperCrownBand,
            0.0);

    // Asymmetric coalescing lower debris/alluvial fan lobes (breaks circular halo ring into organic fan aprons).
    const float fanBand = smoothstep(0.46, 0.70, edificeNorm) * (1.0 - smoothstep(0.84, 0.98, edificeNorm));
    const float fanLobeModulation =
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00058 + float2(-4.1, 1.6), 3u, 63409u) * 0.5 + 0.5;
    const float debrisApronFansMeters =
        52.0 * fanBand * evaluateSafeLandformNonNegativePower(fanLobeModulation, 1.45);

    // 2. Rugged collapsed SE breach amphitheater / rocky valley lowering the SE rim saddle to ~1130-1200 m and
    //    feeding the broad hummocky SE debris-avalanche fan (zero smooth ribbon sliding over the notch!).
    float breachProgress = 0.0;
    const float breachDistanceMeters = evaluateCurvedPathDistanceMeters(
        domainHorizontalMeters, basinCenterMeters + float2(240.0, 200.0), basinCenterMeters + float2(2150.0, 1680.0),
        -150.0, 65.0, breachProgress);
    const float breachHalfWidthMeters = lerp(300.0, 560.0, smoothstep(0.0, 1.0, breachProgress));
    const float breachLateralRatio = breachDistanceMeters / max(breachHalfWidthMeters, 80.0);
    const float breachNotchWeight =
        exp(-0.5 * breachLateralRatio * breachLateralRatio * 1.55) *
        smoothstep(0.0, 0.18, breachProgress) * (1.0 - smoothstep(0.68, 1.0, breachProgress));
    const float breachWallRoughness =
        (evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.0044 + float2(1.7, -2.9), 2u, 63977u) * 32.0 +
         evaluateSimplexNoiseWithGradient2D(domainHorizontalMeters * 0.0092 + float2(-2.4, 3.1), 64153u).x * 14.0) *
        breachNotchWeight;
    const float breachCutMeters = 315.0 * breachNotchWeight - breachWallRoughness;

    // 3. Organic non-periodic radial barranco network carving deep V-shaped troughs and sharp triangular planezes.
    float barrancoMask = 0.0;
    const float rawBarrancoCutMeters =
        evaluateRadialBarrancoNetworkMeters(domainHorizontalMeters, edificeCenterMeters, barrancoMask);
    const float outerFlankGate = smoothstep(0.18, 0.30, edificeNorm) * (1.0 - smoothstep(0.88, 0.99, edificeNorm));
    const float breachCorridorCalm = 1.0 - 0.82 * breachNotchWeight;
    const float clampedBarrancoCutMeters =
        evaluateSmoothMinimum(rawBarrancoCutMeters * outerFlankGate * breachCorridorCalm,
                              primaryEdificeReliefMeters * 0.38, 36.0);

    const float uncollapsedOuterReliefMeters =
        max(primaryEdificeReliefMeters + debrisApronFansMeters - max(breachCutMeters, 0.0) -
                max(clampedBarrancoCutMeters, 0.0),
            0.0);

    // 4. Off-center scalloped 5-arc collapsed summit caldera basin + Wizard-Island-style resurgent inner cone.
    float basinRadius = 0.0;
    float innerHeadwallMask = 0.0;
    float rimProtectionMask = 0.0;
    const float collapsedEdificeMeters = evaluateCollapsedSummitBasinMeters(
        domainHorizontalMeters, basinCenterMeters, uncollapsedOuterReliefMeters, basinRadius, innerHeadwallMask,
        rimProtectionMask);

    float resurgentProtection = 0.0;
    const float resurgentConeLocalMeters = evaluateResurgentInnerConeMeters(
        domainHorizontalMeters, basinCenterMeters + float2(-165.0, 95.0), resurgentProtection);
    const float calderaFloorReferenceMeters = 918.0 + 18.0 * smoothstep(0.0, 0.50, basinRadius);
    const float resurgentConeAbsoluteReliefMeters =
        (resurgentConeLocalMeters > 0.5) ? (calderaFloorReferenceMeters + resurgentConeLocalMeters) : 0.0;
    const float withResurgentConeMeters =
        evaluateSmoothMaximumZeroPreserving(collapsedEdificeMeters, resurgentConeAbsoluteReliefMeters, 24.0);

    // 5. Two bold parasitic flank cones: primary SW breached horseshoe crater cone (~375 m prominence) + secondary NE
    //    crisp cinder cone (~245 m prominence with distinct central summit pit).
    float primaryVentFootprint = 0.0;
    float primaryVentProtection = 0.0;
    const float primaryVentMeters = evaluateParasiticFlankVentMeters(
        domainHorizontalMeters, edificeCenterMeters + float2(-1620.0, 1680.0), float2(960.0, 820.0), 0.72, 375.0, 188.0,
        104.0, normalize(float2(-0.32, 0.95)), 0.66, 64513u, primaryVentFootprint, primaryVentProtection);

    float secondaryVentFootprint = 0.0;
    float secondaryVentProtection = 0.0;
    const float secondaryVentMeters = evaluateParasiticFlankVentMeters(
        domainHorizontalMeters, edificeCenterMeters + float2(2240.0, -1660.0), float2(730.0, 625.0), -0.58, 248.0,
        132.0, 70.0, normalize(float2(0.88, 0.47)), 0.20, 65609u, secondaryVentFootprint, secondaryVentProtection);

    const float ventInfillSuppression = max(primaryVentFootprint, secondaryVentFootprint);
    const float ventBackedEdificeMeters =
        withResurgentConeMeters + max(clampedBarrancoCutMeters, 0.0) * ventInfillSuppression * 0.78 +
        primaryVentMeters + secondaryVentMeters;

    // 6. Three broad, ragged, multi-lobed terraced flow-apron sheets / hummocky debris-avalanche fans grounded cleanly
    //    on the mid-to-lower flanks (360-900 m wide, ZERO skinny toothpaste ribbons or detached plain paddles!):
    //    (A) Broad hummocky SE debris-avalanche & compound flow fan emerging below the SE breach amphitheater,
    //    (B) Overlapping SSE terraced secondary flow-apron lobe flanking the SE debris fan,
    //    (C) Short ragged hummocky flow apron emerging from the SW breached horseshoe parasitic crater into the flank toe.
    float fanFootprintA = 0.0;
    float fanProtectionA = 0.0;
    const float fanSouthEastAvalancheMeters = evaluateHummockyFlowApronFanMeters(
        domainHorizontalMeters, float2(760.0, 640.0), float2(2520.0, 1980.0), -180.0, 75.0, 290.0, 620.0, 68.0, 22.0,
        66701u, fanFootprintA, fanProtectionA);

    float fanFootprintB = 0.0;
    float fanProtectionB = 0.0;
    const float fanSouthSouthEastTerraceMeters = evaluateHummockyFlowApronFanMeters(
        domainHorizontalMeters, float2(680.0, 960.0), float2(1420.0, 2640.0), 160.0, -65.0, 220.0, 460.0, 56.0, 17.0,
        67807u, fanFootprintB, fanProtectionB);

    float fanFootprintC = 0.0;
    float fanProtectionC = 0.0;
    const float fanSouthWestVentApronMeters = evaluateHummockyFlowApronFanMeters(
        domainHorizontalMeters, float2(-1900.0, 1740.0), float2(-2180.0, 2720.0), -95.0, 45.0, 195.0, 390.0, 52.0, 16.0,
        68903u, fanFootprintC, fanProtectionC);

    float combinedFlowApronsMeters =
        evaluateSmoothMaximumZeroPreserving(fanSouthEastAvalancheMeters, fanSouthSouthEastTerraceMeters, 18.0);
    combinedFlowApronsMeters =
        evaluateSmoothMaximumZeroPreserving(combinedFlowApronsMeters, fanSouthWestVentApronMeters, 16.0);
    const float combinedFlowFootprint = saturate(max(max(fanFootprintA, fanFootprintB), fanFootprintC));
    const float combinedFlowProtection = saturate(max(max(fanProtectionA, fanProtectionB), fanProtectionC));

    // Strict zero-tray outer safety feather well inside +-4650 m so the outer perimeter is pure 48.0 m datum plain.
    const float edgeDistanceMeters = max(abs(domainHorizontalMeters.x), abs(domainHorizontalMeters.y));
    const float outerSafetyMask = 1.0 - smoothstep(4220.0, 4600.0, edgeDistanceMeters);

    const float totalReliefMeters =
        (ventBackedEdificeMeters + max(clampedBarrancoCutMeters, 0.0) * combinedFlowFootprint * 0.45 +
         combinedFlowApronsMeters) *
        outerSafetyMask;

    basinRadiusOut = basinRadius;
    innerHeadwallMaskOut = innerHeadwallMask;
    rimProtectionMaskOut =
        saturate(max(rimProtectionMask, max(resurgentProtection, max(primaryVentProtection, secondaryVentProtection))));
    barrancoMaskOut =
        saturate(barrancoMask * outerFlankGate * (1.0 - ventInfillSuppression) * (1.0 - combinedFlowFootprint * 0.85));
    flowProtectionOut = combinedFlowProtection;
    outerSafetyMaskOut = outerSafetyMask;
    return max(totalReliefMeters, 0.0);
}

void evaluateCalderaConeMassif(float2 domainHorizontalMeters, out float elevationMetersOut, out float rockExposureOut,
                               out float structuralSharpnessOut, out float incisionMaskOut, out float dipTangentOut) {
    float basinRadius = 0.0;
    float innerHeadwallMask = 0.0;
    float rimProtectionMask = 0.0;
    float barrancoMask = 0.0;
    float flowProtection = 0.0;
    float outerSafetyMask = 0.0;
    const float centerReliefMeters = evaluateCalderaConeMacroMeters(
        domainHorizontalMeters, basinRadius, innerHeadwallMask, rimProtectionMask, barrancoMask, flowProtection,
        outerSafetyMask);

    const float probeStepMeters = 88.0;
    float unusedBasin = 0.0;
    float unusedWall = 0.0;
    float unusedRim = 0.0;
    float unusedBarranco = 0.0;
    float unusedFlow = 0.0;
    float unusedSafety = 0.0;
    const float eastRelief = evaluateCalderaConeMacroMeters(
        domainHorizontalMeters + float2(probeStepMeters, 0.0), unusedBasin, unusedWall, unusedRim, unusedBarranco,
        unusedFlow, unusedSafety);
    const float westRelief = evaluateCalderaConeMacroMeters(
        domainHorizontalMeters - float2(probeStepMeters, 0.0), unusedBasin, unusedWall, unusedRim, unusedBarranco,
        unusedFlow, unusedSafety);
    const float southRelief = evaluateCalderaConeMacroMeters(
        domainHorizontalMeters + float2(0.0, probeStepMeters), unusedBasin, unusedWall, unusedRim, unusedBarranco,
        unusedFlow, unusedSafety);
    const float northRelief = evaluateCalderaConeMacroMeters(
        domainHorizontalMeters - float2(0.0, probeStepMeters), unusedBasin, unusedWall, unusedRim, unusedBarranco,
        unusedFlow, unusedSafety);

    const float2 macroGradient =
        float2(eastRelief - westRelief, southRelief - northRelief) / (2.0 * probeStepMeters);
    const float macroSlopeMagnitude = length(macroGradient);

    // Clean macro-meso rock rib articulation along upper shoulders & planeze flanks (3 octaves, calmer amplitude to
    // keep flanks monumental & sculptural with zero fuzzy foil crinkle, extending cleanly up to the outer rim!).
    const float mesoFlankTurbulenceMeters = evaluateSlopeModulatedMesoTurbulenceMeters(
        domainHorizontalMeters, macroGradient, 540.0, 3u, 0.76, 0.30, 0.64, 0.12, 0.34, 27.0, 71119u);
    const float mesoSupportGate = smoothstep(58.0, 220.0, centerReliefMeters) * smoothstep(0.92, 1.06, basinRadius) *
                                  (1.0 - flowProtection * 0.65) * outerSafetyMask;
    const float finalReliefMeters = max(centerReliefMeters + mesoFlankTurbulenceMeters * mesoSupportGate, 0.0);

    const float flankRockExposure =
        smoothstep(0.32, 0.68, macroSlopeMagnitude) * smoothstep(120.0, 460.0, finalReliefMeters);
    const float rockExposure =
        saturate(max(max(innerHeadwallMask, flankRockExposure), max(rimProtectionMask * 0.78, flowProtection * 0.65)));

    elevationMetersOut = 48.0 + finalReliefMeters;
    rockExposureOut = rockExposure;
    structuralSharpnessOut = saturate(
        max(max(rimProtectionMask, flowProtection * 0.90), flankRockExposure * 0.26) * (1.0 - barrancoMask * 0.65));
    incisionMaskOut = saturate(barrancoMask * 0.90);
    dipTangentOut = 0.38;
}
