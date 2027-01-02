// Pure physical-geometric outer flank primitives for Regime 3 (Caldera Cone Massif): 13 deep irregularly spaced
// sinuous radial barrancos + 7 Y-branching tributaries (zero periodic angular spokes!), 2 bold parasitic flank cones
// with crisp horseshoe/central vent pits, and broad ragged multi-lobed terraced flow-apron sheets / hummocky debris
// fans grounded cleanly on mid-to-lower flanks (zero skinny toothpaste ribbons). Strictly physical-geometric mechanisms.
#pragma once

#include "landform-sculpture/CalderaConeBasinPrimitives.slang"
#include "landform-sculpture/FoldedSlabShapingPrimitives.slang"

float evaluateSingleBarrancoTroughMeters(float2 sampleMeters, float2 startMeters, float2 endMeters,
                                         float primaryArcMeters, float secondaryArcMeters, float headHalfWidthMeters,
                                         float mouthHalfWidthMeters, float depthMeters, out float weightOut) {
    float pathFraction = 0.0;
    const float pathDistanceMeters = evaluateCurvedPathDistanceMeters(
        sampleMeters, startMeters, endMeters, primaryArcMeters, secondaryArcMeters, pathFraction);
    const float activeHalfWidthMeters =
        lerp(headHalfWidthMeters, mouthHalfWidthMeters, evaluateSafeLandformNonNegativePower(pathFraction, 0.88));
    const float lateralRatio = pathDistanceMeters / max(activeHalfWidthMeters, 55.0);
    // Crisp V-shaped radial trough profile carving deep barrancos and leaving sharp triangular planeze interfluves.
    const float beveledLateral = evaluateBeveledAbsolute(lateralRatio, 0.22);
    const float troughCrossProfile = exp(-0.5 * beveledLateral * beveledLateral * 2.35);
    const float headRamp = smoothstep(0.0, 0.14, pathFraction);
    const float apronFade = 1.0 - smoothstep(0.76, 1.0, pathFraction);
    const float weight = troughCrossProfile * headRamp * apronFade;
    weightOut = weight;
    return depthMeters * weight * lerp(1.0, 0.30, evaluateSafeLandformNonNegativePower(pathFraction, 0.80));
}

// Thirteen irregularly spaced non-periodic curved radial barrancos plus seven Y-branching tributaries (zero periodic
// angular spokes or umbrella pleats!) carving bold 75-155 m V-shaped radial barrancos and sharp triangular planezes.
float evaluateRadialBarrancoNetworkMeters(float2 domainHorizontalMeters, float2 edificeCenterMeters,
                                          out float barrancoMaskOut) {
    const float2 deltaFromEdifice = domainHorizontalMeters - edificeCenterMeters;
    const float radialSquared = dot(deltaFromEdifice, deltaFromEdifice);
    if (radialSquared < 760.0 * 760.0 || radialSquared > 4650.0 * 4650.0) {
        barrancoMaskOut = 0.0;
        return 0.0;
    }

    const float2 meanderWarpMeters = float2(
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00054 + float2(3.1, -2.6), 2u, 58109u),
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00054 + float2(-2.2, 4.3), 2u, 59233u)) * 185.0;
    const float2 sampleMeters = deltaFromEdifice + meanderWarpMeters;

    // Packed (azimuthRadians, startRadiusMeters, endRadiusMeters, depthMeters) — intentionally irregular angular gaps.
    static const float4 primaryChannels[13] = {
        float4(0.16, 1140.0, 4080.0, 108.0), float4(1.29, 1010.0, 4280.0, 154.0), float4(1.70, 1220.0, 4000.0, 98.0),
        float4(2.04, 1050.0, 4180.0, 134.0), float4(2.71, 1080.0, 4160.0, 148.0), float4(3.09, 1280.0, 3920.0, 100.0),
        float4(3.58, 980.0, 4300.0, 158.0),  float4(3.96, 1150.0, 4100.0, 118.0), float4(4.52, 1020.0, 4220.0, 142.0),
        float4(4.90, 1320.0, 3880.0, 86.0),  float4(5.34, 1050.0, 4180.0, 136.0), float4(5.96, 1180.0, 4040.0, 124.0),
        float4(6.21, 1400.0, 3820.0, 82.0),
    };
    static const float2 primaryArcsAndWidths[13] = {
        float2(215.0, 130.0),  float2(-275.0, 168.0), float2(185.0, 124.0),  float2(-225.0, 150.0),
        float2(250.0, 162.0),  float2(-180.0, 126.0), float2(265.0, 172.0),  float2(-205.0, 142.0),
        float2(235.0, 158.0),  float2(-165.0, 120.0), float2(225.0, 152.0),  float2(-210.0, 146.0),
        float2(155.0, 118.0),
    };

    float combinedCutMeters = 0.0;
    float combinedMask = 0.0;
    [loop]
    for (uint channelIndex = 0u; channelIndex < 13u; ++channelIndex) {
        const float4 channelSpecification = primaryChannels[channelIndex];
        const float2 arcWidth = primaryArcsAndWidths[channelIndex];
        const float2 radialUnit = float2(cos(channelSpecification.x), sin(channelSpecification.x));
        float weight = 0.0;
        const float cutMeters = evaluateSingleBarrancoTroughMeters(
            sampleMeters, radialUnit * channelSpecification.y, radialUnit * channelSpecification.z, arcWidth.x,
            -arcWidth.x * 0.34, arcWidth.y, arcWidth.y * 2.40, channelSpecification.w, weight);
        combinedCutMeters = evaluateSmoothMaximumZeroPreserving(combinedCutMeters, cutMeters, 24.0);
        combinedMask = max(combinedMask, weight);
    }

    // Seven Y-branching tributaries starting high on wide planezes and fusing smoothly into neighboring main troughs.
    static const float4 tributaryEndpoints[7] = {
        float4(1.04, 1280.0, 1.29, 2740.0), float4(2.42, 1150.0, 2.71, 2500.0), float4(3.32, 1210.0, 3.58, 2800.0),
        float4(4.22, 1130.0, 4.52, 2620.0), float4(5.11, 1250.0, 5.34, 2760.0), float4(5.68, 1330.0, 5.96, 2820.0),
        float4(1.49, 1360.0, 1.70, 2820.0),
    };
    [loop]
    for (uint tributaryIndex = 0u; tributaryIndex < 7u; ++tributaryIndex) {
        const float4 tributarySpecification = tributaryEndpoints[tributaryIndex];
        const float2 startPoint =
            float2(cos(tributarySpecification.x), sin(tributarySpecification.x)) * tributarySpecification.y;
        const float2 joinPoint =
            float2(cos(tributarySpecification.z), sin(tributarySpecification.z)) * tributarySpecification.w;
        float weight = 0.0;
        const float cutMeters = evaluateSingleBarrancoTroughMeters(
            sampleMeters, startPoint, joinPoint, 105.0, -38.0, 102.0, 166.0, 92.0, weight);
        combinedCutMeters = evaluateSmoothMaximumZeroPreserving(combinedCutMeters, cutMeters, 22.0);
        combinedMask = max(combinedMask, weight * 0.92);
    }

    barrancoMaskOut = saturate(combinedMask);
    return combinedCutMeters;
}

// Asymmetric parasitic flank cone with radial flank ribbing, crisp angular/breached horseshoe summit crater rim, and
// smooth concave skirt blending organically into the main edifice flank.
float evaluateParasiticFlankVentMeters(float2 domainHorizontalMeters, float2 ventCenterMeters,
                                       float2 baseSemiAxesMeters, float rotationRadians, float prominenceMeters,
                                       float pitRadiusMeters, float pitDepthMeters, float2 breachDirectionUnit,
                                       float breachStrength, uint seedSalt, out float ventFootprintOut,
                                       out float ventProtectionOut) {
    const float2 deltaMeters = domainHorizontalMeters - ventCenterMeters;
    const float maximumBoundMeters = max(baseSemiAxesMeters.x, baseSemiAxesMeters.y) * 1.28;
    if (dot(deltaMeters, deltaMeters) > maximumBoundMeters * maximumBoundMeters) {
        ventFootprintOut = 0.0;
        ventProtectionOut = 0.0;
        return 0.0;
    }
    const float deltaLengthMeters = max(length(deltaMeters), 1.0);
    const float2 radialUnit = deltaMeters / deltaLengthMeters;
    const float2 warpMeters = float2(
        evaluateSimplexNoiseWithGradient2D(domainHorizontalMeters * 0.0020 + float2(2.1, -1.5), seedSalt).x,
        evaluateSimplexNoiseWithGradient2D(domainHorizontalMeters * 0.0020 + float2(-2.7, 3.3), seedSalt ^ 0x4E31u).x) *
        (min(baseSemiAxesMeters.x, baseSemiAxesMeters.y) * 0.075);
    const float coneNorm = evaluateRotatedEllipseNorm(deltaMeters + warpMeters, baseSemiAxesMeters, rotationRadians);
    const float radialRemainder = saturate(1.0 - coneNorm);

    const float2 rillSampleMeters = domainHorizontalMeters - radialUnit * (deltaLengthMeters * 0.40);
    const float skirtRibbing =
        1.0 + 0.085 * evaluateSimplexNoiseWithGradient2D(rillSampleMeters * 0.0072 + float2(-1.6, 2.9), seedSalt ^ 0x71B3u).x *
                  smoothstep(0.08, 0.56, radialRemainder);
    const float rimCragVariation =
        1.0 + 0.065 * evaluateSimplexNoiseWithGradient2D(domainHorizontalMeters * 0.0062 + float2(3.4, -2.1), seedSalt ^ 0x8A27u).x *
                  smoothstep(0.45, 0.85, radialRemainder);
    const float rawProminenceMeters =
        prominenceMeters * evaluateSafeLandformNonNegativePower(radialRemainder, 1.54) * skirtRibbing * rimCragVariation;

    const float normalizedPit = length((deltaMeters + warpMeters * 0.42) / max(pitRadiusMeters, 35.0));
    const float pitFloorMeters = max(prominenceMeters - pitDepthMeters, 0.0);
    const float pitEnvelopeMeters = pitFloorMeters + max(normalizedPit - 0.14, 0.0) * (pitDepthMeters * 1.72);

    const float breachProjection = dot(deltaMeters, breachDirectionUnit);
    const float2 breachPerpendicularUnit = float2(-breachDirectionUnit.y, breachDirectionUnit.x);
    const float breachLateral = abs(dot(deltaMeters, breachPerpendicularUnit));
    const float breachSlotMask = smoothstep(-pitRadiusMeters * 0.15, pitRadiusMeters * 0.85, breachProjection) *
                                 (1.0 - smoothstep(pitRadiusMeters * 1.25, pitRadiusMeters * 2.95, breachProjection)) *
                                 (1.0 - smoothstep(pitRadiusMeters * 0.35, pitRadiusMeters * 1.05, breachLateral));
    const float sculptedMeters =
        max(evaluateSmoothMinimum(rawProminenceMeters, pitEnvelopeMeters, 15.0) -
                pitDepthMeters * breachStrength * breachSlotMask,
            0.0);

    ventFootprintOut = smoothstep(0.04, 0.48, radialRemainder);
    ventProtectionOut = saturate(smoothstep(0.32, 0.76, radialRemainder) * 0.94);
    return sculptedMeters;
}

// Broad, ragged, multi-lobed terraced flow-apron sheet / hummocky debris-avalanche fan grounded cleanly on mid-to-lower
// flanks (varying width 360-900 m, ragged overlapping compound sub-lobes, compressional pressure-ridge steps, and rocky
// hummocky tops merging organically into the cone toe — ZERO skinny uniform toothpaste ribbons!).
float evaluateHummockyFlowApronFanMeters(float2 domainHorizontalMeters, float2 startMeters, float2 endMeters,
                                         float primaryArcMeters, float secondaryArcMeters, float upperHalfWidthMeters,
                                         float fanHalfWidthMeters, float thicknessMeters, float hummockStrengthMeters,
                                         uint seedSalt, out float fanFootprintOut, out float fanProtectionOut) {
    const float2 broadWarpMeters = float2(
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00105 + float2(1.8, -2.9), 2u, seedSalt),
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00105 + float2(-3.2, 2.1), 2u, seedSalt ^ 0x6B1Du)) *
        135.0;
    const float2 raggedEdgeWarpMeters = float2(
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.0036 + float2(-2.1, 3.7), 2u, seedSalt ^ 0x3A59u),
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.0036 + float2(4.3, -1.9), 2u, seedSalt ^ 0x7D43u)) *
        68.0;
    const float2 axisVector = endMeters - startMeters;
    const float pathLengthMeters = max(length(axisVector), 1.0);
    const float2 tangentUnit = axisVector / pathLengthMeters;
    const float2 normalUnit = float2(-tangentUnit.y, tangentUnit.x);
    const float2 relativeMeters = (domainHorizontalMeters + broadWarpMeters + raggedEdgeWarpMeters) - startMeters;
    const float alongMeters = dot(relativeMeters, tangentUnit);
    const float alongFraction = saturate(alongMeters / pathLengthMeters);
    const float lateralCurveMeters =
        primaryArcMeters * sin(alongFraction * 3.14159265) + secondaryArcMeters * sin(alongFraction * 6.28318530);
    const float signedLateralMeters = dot(relativeMeters, normalUnit) - lateralCurveMeters;

    const float fanSpread = evaluateSafeLandformNonNegativePower(smoothstep(0.06, 0.96, alongFraction), 0.85);
    const float irregularWidthScale =
        1.0 + 0.30 * evaluateSimplexNoiseWithGradient2D(float2(alongFraction * 3.8, signedLateralMeters * 0.0014),
                                                        seedSalt ^ 0x2F11u).x;
    const float activeHalfWidthMeters = lerp(upperHalfWidthMeters, fanHalfWidthMeters, fanSpread) * irregularWidthScale;
    const float widthRatio = abs(signedLateralMeters) / max(activeHalfWidthMeters, 95.0);
    const float distalOvershoot =
        max(alongMeters - pathLengthMeters * 0.80, 0.0) / max(fanHalfWidthMeters * 0.48, 85.0);
    const float edgeNorm = sqrt(widthRatio * widthRatio + distalOvershoot * distalOvershoot);

    // Ragged multi-fingered apron boundary + overlapping shorter terraced upper flow sheet + compressional ridges.
    const float onsetRamp = smoothstep(0.0, 0.24, alongMeters / pathLengthMeters);
    const float toeTaper = 1.0 - smoothstep(0.76, 1.04, edgeNorm);
    const float basalApronSheet = toeTaper * onsetRamp;
    const float upperTerraceDistal =
        max(alongMeters - pathLengthMeters * 0.56, 0.0) / max(fanHalfWidthMeters * 0.36, 70.0);
    const float upperTerraceLateral = (signedLateralMeters - fanHalfWidthMeters * 0.14) / max(activeHalfWidthMeters * 0.66, 70.0);
    const float upperTerraceNorm = sqrt(upperTerraceLateral * upperTerraceLateral + upperTerraceDistal * upperTerraceDistal);
    const float upperTerraceLobe = (1.0 - smoothstep(0.68, 1.02, upperTerraceNorm)) * smoothstep(0.06, 0.28, alongFraction);

    const float pressurePhase = alongFraction * 14.0 - widthRatio * widthRatio * 2.0;
    const float compressionalSteps =
        evaluateSimplexNoiseWithGradient2D(float2(pressurePhase, widthRatio * 1.9), seedSalt ^ 0x91A7u).x * 8.5;
    const float hummockField =
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.0052 + float2(2.6, -3.8), 3u, seedSalt ^ 0xB419u) *
        hummockStrengthMeters;

    const float combinedMeters =
        thicknessMeters * basalApronSheet * lerp(0.88, 0.58, smoothstep(0.55, 1.0, alongFraction)) +
        thicknessMeters * 0.44 * upperTerraceLobe +
        (compressionalSteps + hummockField) * basalApronSheet * smoothstep(0.14, 0.42, alongFraction);

    fanFootprintOut = saturate(basalApronSheet);
    fanProtectionOut = saturate(max(basalApronSheet * 0.72, upperTerraceLobe * 0.88));
    return max(combinedMeters, 0.0);
}
