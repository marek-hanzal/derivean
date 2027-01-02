// Physical-geometric structural relief primitives for high-relief fault-riven twin crest massifs (Preset 10:
// asymmetric twin jagged peak blocks bisected through a high saddle by a deep linear-sinuous tectonic fault V-gorge,
// priming Operator 10 MassWastingLandslidePass on the towering gorge wall) and undulating rolling foothills rising
// progressively into steeper upland back-horizon ridges (Preset 11).
// Strictly physical-geometric names, zero named geological entities, zero abbreviations, strictly <= 250 lines.
#pragma once

#include "landform-sculpture/FoldedSlabMesoErosion.slang"
#include "landform-sculpture/FoldedSlabShapingPrimitives.slang"
#include "meso-evolution/MesoEvolutionTypes.slang"

// Preset 10: Asymmetric twin jagged crest massifs sliced diagonally through a high bridging saddle by a deep tectonic
// fault V-gorge, with seamless concave basal pediments (ZERO outer scalloped ring!) and a bold Bergsturz wall.
void evaluateFaultRivenCrestMassifSurface(float2 domainHorizontalMeters, MesoTectonicStratigraphyUniforms uniforms,
                                          out float elevationMetersOut, out float initialAlluvialMetersOut,
                                          out float structuralSharpnessOut) {
    const uint seedSalt = uniforms.passModeDimensionSeedAndFlags.z;
    const float baseElevationMeters = uniforms.tectonicBaseSlopeAndAmplitude.x;
    const float upliftAmplitudeMeters = max(uniforms.tectonicBaseSlopeAndAmplitude.w, 1200.0);
    const float gorgeDepthMeters = max(uniforms.tectonicBasinAndFault.x, 580.0);

    const float2 macroWarp = float2(
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00020 + float2(2.6, -1.8), 2u, seedSalt ^ 0x1B31u),
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00020 + float2(-3.4, 2.2), 2u, seedSalt ^ 0x2D47u)) *
                             380.0;
    const float2 warpedMeters = domainHorizontalMeters + macroWarp;

    // 1. Western Towering Jagged Massif (pyramidal horn at (-2180, -760) + steep SE spur wall overlooking the gorge).
    const float westArmSouthWest = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(-2180.0, -760.0), float2(-4580.0, 2120.0), 340.0, upliftAmplitudeMeters * 1.12, 0.0,
        1740.0, 2120.0, 1680.0, 2060.0, 0.0, 42.0, 1.98, 1.04);
    const float westArmNorthWest = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(-2180.0, -760.0), float2(-4320.0, -3420.0), -280.0, upliftAmplitudeMeters * 1.08, 0.0,
        1640.0, 2020.0, 1680.0, 2060.0, 0.0, 42.0, 1.98, 1.06);
    const float westArmNorthEast = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(-2180.0, -760.0), float2(-420.0, -3980.0), 320.0, upliftAmplitudeMeters * 1.06, 0.0,
        1620.0, 1980.0, 1580.0, 1940.0, 0.0, 44.0, 1.98, 1.06);
    const float westArmSouthEast = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(-2180.0, -760.0), float2(-920.0, 3180.0), -360.0, upliftAmplitudeMeters * 1.06, 0.0,
        1600.0, 1960.0, 1640.0, 2000.0, 0.0, 44.0, 1.95, 1.04);
    const float westLowerSpur = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(-1520.0, 1180.0), float2(-3960.0, 3680.0), -220.0, upliftAmplitudeMeters * 0.70, 0.0,
        1420.0, 1820.0, 1460.0, 1860.0, 0.0, 52.0, 2.04, 1.08);

    float westMassifMeters = evaluateSmoothMaximumZeroPreserving(westArmSouthWest, westArmNorthWest, 195.0);
    westMassifMeters = evaluateSmoothMaximumZeroPreserving(westMassifMeters, westArmNorthEast, 205.0);
    westMassifMeters = evaluateSmoothMaximumZeroPreserving(westMassifMeters, westArmSouthEast, 205.0);
    westMassifMeters = evaluateSmoothMaximumZeroPreserving(westMassifMeters, westLowerSpur, 240.0);

    // 2. Eastern Towering Fault-Uplifted Counter-Massif (C2-smooth exponent ~2.04 feathers invisibly to the plain!).
    const float eastArmNorthEast = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(2260.0, -480.0), float2(4360.0, -3720.0), -320.0, upliftAmplitudeMeters * 1.06, 0.0,
        1760.0, 2180.0, 1720.0, 2140.0, 0.0, 44.0, 2.02, 1.06);
    const float eastArmEast = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(2260.0, -480.0), float2(4580.0, 860.0), 260.0, upliftAmplitudeMeters * 1.04, 0.0,
        1740.0, 2180.0, 1780.0, 2200.0, 0.0, 44.0, 2.04, 1.08);
    const float eastArmSouth = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(2260.0, -480.0), float2(2540.0, 3880.0), 340.0, upliftAmplitudeMeters * 1.02, 0.0,
        1620.0, 2040.0, 1780.0, 2180.0, 0.0, 46.0, 2.00, 1.06);
    const float eastNorthButtress = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(2260.0, -480.0), float2(1140.0, -3560.0), 240.0, upliftAmplitudeMeters * 0.96, 0.0,
        1540.0, 1940.0, 1640.0, 2040.0, 0.0, 46.0, 2.02, 1.06);
    const float eastSouthEastSpur = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(2460.0, 1420.0), float2(4360.0, 3360.0), -210.0, upliftAmplitudeMeters * 0.66, 0.0,
        1420.0, 1840.0, 1480.0, 1900.0, 0.0, 54.0, 2.06, 1.10);

    float eastMassifMeters = evaluateSmoothMaximumZeroPreserving(eastArmNorthEast, eastArmEast, 195.0);
    eastMassifMeters = evaluateSmoothMaximumZeroPreserving(eastMassifMeters, eastArmSouth, 205.0);
    eastMassifMeters = evaluateSmoothMaximumZeroPreserving(eastMassifMeters, eastNorthButtress, 200.0);
    eastMassifMeters = evaluateSmoothMaximumZeroPreserving(eastMassifMeters, eastSouthEastSpur, 235.0);

    // 3. High Connecting Saddle Col bisected cleanly by the deep diagonal tectonic fault V-gorge.
    const float highSaddleBridge = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(-1780.0, -980.0), float2(1980.0, -680.0), -280.0, upliftAmplitudeMeters * 0.80,
        upliftAmplitudeMeters * 0.78, 1380.0, 1420.0, 1420.0, 1460.0, 0.0, 68.0, 1.52, 1.00);
    float combinedMassifMeters = evaluateSmoothMaximumZeroPreserving(westMassifMeters, eastMassifMeters, 220.0);
    combinedMassifMeters = evaluateSmoothMaximumZeroPreserving(combinedMassifMeters, highSaddleBridge, 225.0);

    // 4. Deep Linear-Sinuous Tectonic Fault V-Gorge slicing diagonally NNW -> SSE cleanly through the high saddle!
    const float faultCurveMeters =
        evaluateSimplexFractalNoise2D(float2(domainHorizontalMeters.y * 0.00028, 2.1), 2u, seedSalt ^ 0x4F73u) * 240.0;
    const float gorgeAxisEast = -160.0 + domainHorizontalMeters.y * 0.14 + faultCurveMeters;
    const float gorgeLateralMeters = abs(domainHorizontalMeters.x - gorgeAxisEast);
    const float gorgeHalfWidthMeters =
        lerp(560.0, 960.0, smoothstep(-3600.0, 3800.0, domainHorizontalMeters.y)) *
        lerp(0.86, 1.16, 0.5 + 0.5 * evaluateSimplexNoiseWithGradient2D(
                                         float2(domainHorizontalMeters.y * 0.00055, -1.7), seedSalt ^ 0x62A9u)
                                           .x);
    const float gorgeNormalized = gorgeLateralMeters / max(gorgeHalfWidthMeters, 240.0);
    const float faultGorgeProfile =
        evaluateSafeMesoNonNegativePower(1.0 - smoothstep(0.06, 1.14, gorgeNormalized), 1.38);
    float sideGorgeProgress = 0.0;
    const float sideGorgeDistance = evaluateCurvedPathDistanceMeters(
        domainHorizontalMeters, float2(-2480.0, -2420.0), float2(-240.0, -480.0), 190.0, -60.0, sideGorgeProgress);
    const float sideGorgeCut =
        (1.0 - smoothstep(95.0, lerp(310.0, 560.0, sideGorgeProgress), sideGorgeDistance)) *
        smoothstep(0.05, 0.25, sideGorgeProgress);

    const float gorgeCutMeters =
        max(faultGorgeProfile * gorgeDepthMeters * lerp(1.08, 0.78, smoothstep(-1600.0, 3200.0, domainHorizontalMeters.y)),
            sideGorgeCut * gorgeDepthMeters * 0.52);
    const float carvedMassifMeters = max(combinedMassifMeters - min(gorgeCutMeters, combinedMassifMeters * 0.88), 0.0);

    // 5. Crisp Alpine ridged multifractal + oblique dipping bedrock ribs + strictly monotonic concave pediment so
    //    outer footslopes feather invisibly to the plain (ZERO scalloped outer rim ring!).
    const float3 alpineRidges = evaluateErodedRidgedMultifractal2D(
        warpedMeters + float2(-480.0, 720.0), 1.0 / 1850.0, 5u, 1.98, 0.50, 0.16, 0.84, 0.24, 0.70, seedSalt ^ 0x89A1u);
    const float3 bedrockFabric = evaluateObliqueBedrockFabricSignals(domainHorizontalMeters, carvedMassifMeters, 0.14, 2.0);
    const float flankSupport = smoothstep(85.0, 360.0, carvedMassifMeters) * (1.0 - faultGorgeProfile * 0.45);
    const float structuralRibsMeters =
        ((bedrockFabric.x * 0.62 + bedrockFabric.y * 0.38) * 58.0 - bedrockFabric.z * 64.0) * flankSupport;
    const float monotonicPedimentMeters =
        68.0 * evaluateSafeMesoNonNegativePower(smoothstep(0.0, 760.0, carvedMassifMeters), 1.65) *
        (1.0 - 0.52 * faultGorgeProfile);
    const float edgeSafetyFade =
        1.0 - smoothstep(4360.0, 4940.0, max(abs(domainHorizontalMeters.x), abs(domainHorizontalMeters.y)));
    const float finalReliefMeters =
        max((carvedMassifMeters * lerp(0.84, 1.18, alpineRidges.x) + structuralRibsMeters + monotonicPedimentMeters) *
                edgeSafetyFade,
            0.0);

    elevationMetersOut = max(baseElevationMeters + finalReliefMeters, 48.0);
    initialAlluvialMetersOut =
        saturate(faultGorgeProfile * smoothstep(-800.0, 3600.0, domainHorizontalMeters.y) * 0.75) * 10.0;
    structuralSharpnessOut =
        saturate(smoothstep(180.0, 780.0, finalReliefMeters) * 0.75 + faultGorgeProfile * 0.45);
}

// Preset 11: Natural undulating rolling foothills (~160-560 m relief) with softly rounded interlocking pastoral hills
// merging seamlessly into winding valleys (100% C2 smooth multiplicative carving — ZERO flat-floor rim crease!) and
// climbing progressively into steeper upland ridges along the far northern horizon.
void evaluateRollingFoothillGradientSurface(float2 domainHorizontalMeters, MesoTectonicStratigraphyUniforms uniforms,
                                            out float elevationMetersOut, out float initialAlluvialMetersOut,
                                            out float structuralSharpnessOut) {
    const uint seedSalt = uniforms.passModeDimensionSeedAndFlags.z;
    const float baseElevationMeters = uniforms.tectonicBaseSlopeAndAmplitude.x;
    const float upliftAmplitudeMeters = max(uniforms.tectonicBaseSlopeAndAmplitude.w, 340.0);

    const float horizonWarpMeters =
        evaluateSimplexFractalNoise2D(float2(domainHorizontalMeters.x * 0.00022, 1.9), 2u, seedSalt ^ 0x31A9u) * 680.0;
    const float backClimbProgress = 1.0 - smoothstep(-4400.0, 850.0, domainHorizontalMeters.y + horizonWarpMeters);
    const float backRangeMask = smoothstep(0.46, 0.96, backClimbProgress);

    const float2 gentleWarp = float2(
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00020 + float2(1.4, -2.6), 2u, seedSalt ^ 0x42B7u),
        evaluateSimplexFractalNoise2D(domainHorizontalMeters * 0.00020 + float2(-2.8, 3.1), 2u, seedSalt ^ 0x53C9u)) *
                              420.0;
    const float2 warpedMeters = domainHorizontalMeters + gentleWarp;

    const float broadRollingHills =
        evaluateSimplexFractalNoise2D(warpedMeters * 0.00038 + float2(2.1, -1.7), 3u, seedSalt ^ 0x64DBu) * 0.5 + 0.5;
    const float secondaryHillocks =
        evaluateSimplexFractalNoise2D(warpedMeters * 0.00084 + float2(-3.5, 2.4), 3u, seedSalt ^ 0x75EDu) * 0.5 + 0.5;
    const float smoothHillField = smoothstep(0.12, 0.88, broadRollingHills * 0.66 + secondaryHillocks * 0.34);
    const float foothillHeightMeters =
        lerp(56.0, 215.0, backClimbProgress) +
        smoothHillField * lerp(180.0, 325.0, backClimbProgress) * (upliftAmplitudeMeters / 360.0);

    // Steeper, crisper upland ridges rising gracefully along the far northern horizon!
    const float3 backRangeRidges = evaluateErodedRidgedMultifractal2D(
        warpedMeters + float2(420.0, -640.0), 1.0 / 2150.0, 4u, 2.00, 0.48, 0.22, 0.72, 0.16, 0.54, seedSalt ^ 0x86FFu);
    const float backWestRidge = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(-2120.0, -3420.0), float2(-4540.0, -1920.0), 260.0, 440.0, 0.0, 1480.0, 1780.0, 1520.0,
        1820.0, 0.0, 110.0, 1.44, 1.04);
    const float backCenterRidge = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(680.0, -3680.0), float2(-1560.0, -1720.0), -340.0, 495.0, 0.0, 1520.0, 1820.0, 1480.0,
        1780.0, 0.0, 105.0, 1.42, 1.04);
    const float backEastRidge = evaluateBranchingRidgeArmMeters(
        warpedMeters, float2(680.0, -3680.0), float2(4260.0, -2280.0), 310.0, 485.0, 0.0, 1460.0, 1760.0, 1540.0,
        1840.0, 0.0, 105.0, 1.42, 1.04);
    float backHorizonSkeleton = evaluateSmoothMaximumZeroPreserving(backCenterRidge, backEastRidge, 220.0);
    backHorizonSkeleton = evaluateSmoothMaximumZeroPreserving(backHorizonSkeleton, backWestRidge, 230.0);
    const float backHighlandRiseMeters =
        backHorizonSkeleton * lerp(0.76, 1.24, backRangeRidges.x) + backRangeMask * backRangeRidges.x * 215.0;

    // Two smoothly integrated pastoral winding valleys using pure C2 Gaussian/multiplicative attenuation so rolling
    // hillslopes merge invisibly into soft concave valley floors (ZERO sharp flat-floor road crease!).
    const float westValleyAxisEast =
        -1280.0 + domainHorizontalMeters.y * 0.16 +
        evaluateSimplexFractalNoise2D(float2(domainHorizontalMeters.y * 0.00030, 1.5), 2u, seedSalt ^ 0x9123u) * 760.0;
    const float eastValleyAxisEast =
        1640.0 - domainHorizontalMeters.y * 0.18 +
        evaluateSimplexFractalNoise2D(float2(domainHorizontalMeters.y * 0.00028, -2.7), 2u, seedSalt ^ 0xA235u) * 720.0;
    const float westValleyScale = lerp(420.0, 960.0, smoothstep(-3200.0, 3400.0, domainHorizontalMeters.y));
    const float eastValleyScale = lerp(400.0, 900.0, smoothstep(-3200.0, 3400.0, domainHorizontalMeters.y));
    const float westValleyRatio = (domainHorizontalMeters.x - westValleyAxisEast) / max(westValleyScale, 200.0);
    const float eastValleyRatio = (domainHorizontalMeters.x - eastValleyAxisEast) / max(eastValleyScale, 200.0);
    const float westValleyMask = exp(-0.5 * westValleyRatio * westValleyRatio * 1.45);
    const float eastValleyMask = exp(-0.5 * eastValleyRatio * eastValleyRatio * 1.45);
    const float pastoralValleyMask = saturate(max(westValleyMask, eastValleyMask));

    // Gentle multiplicative valley depression preserves organic micro-undulation right into the soft valley bottom.
    const float uncarvedReliefMeters = foothillHeightMeters + backHighlandRiseMeters;
    const float valleyAttenuation = 1.0 - pastoralValleyMask * lerp(0.56, 0.44, smoothstep(-2800.0, 3200.0, domainHorizontalMeters.y));
    const float rawReliefMeters = max(uncarvedReliefMeters * valleyAttenuation, 0.0);
    const float perimeterFeather =
        1.0 - smoothstep(4520.0, 4960.0, max(abs(domainHorizontalMeters.x), abs(domainHorizontalMeters.y))) * 0.42;

    elevationMetersOut = max(baseElevationMeters + rawReliefMeters * perimeterFeather, 48.0);
    initialAlluvialMetersOut = saturate(pastoralValleyMask * 0.72) * 12.0;
    structuralSharpnessOut = saturate(backRangeMask * 0.62 + (1.0 - pastoralValleyMask) * 0.16);
}
