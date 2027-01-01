// Pure physical-geometric arid deflation basin, crisp flat-topped stratified desert mesas & streamlined yardangs,
// dead-flat interdune playa floors, isolated crescentic barchan dunes, and ZERO-fold smooth skewed-harmonic sinuous
// transverse mega-dune chains (~12 deg windward back, crisp ~31 deg lee slip-face). Strictly <= 250 lines.
#pragma once

#include "landform-sculpture/FoldedSlabNoiseCommon.slang"
#include "meso-evolution/MesoEvolutionTypes.slang"

// Crisp wind-drifted asymmetric dune wave: smooth monotonic skewed-harmonic phase sharpened into a clean single
// knife-edge brink (~12 deg convex windward stoss meeting crisp ~31 deg lee slip-face) with wide flat interdune playa
// corridors (ZERO phase-wrap tears, ZERO X-fold star artifacts!).
float evaluateSmoothAsymmetricDuneWave(float continuousPhaseRadians, float troughFloorThreshold) {
    const float skewedPhase =
        continuousPhaseRadians - 0.68 * sin(continuousPhaseRadians) - 0.18 * sin(2.0 * continuousPhaseRadians);
    // Sharpened continuous wave crest: 1 - |cos(skewedPhase / 2)| peaks crisply along every dune brink with zero jumps!
    const float sharpCrestWave = 1.0 - abs(cos(skewedPhase * 0.5));
    const float smoothFloor = smoothstep(troughFloorThreshold, 1.0, sharpCrestWave);
    return pow(smoothFloor, 1.18);
}

// Smooth, tear-free isolated crescentic barchan dunes on dead-flat interdune playa (3x3 jittered neighborhood).
float evaluateIsolatedBarchanFieldMeters(float2 alongCrossMeters, float cellSpacingMeters, float sandSupplyMeters,
                                         uint seedSalt) {
    const float inverseCell = 1.0 / max(cellSpacingMeters, 150.0);
    const float2 gridCoordinate = alongCrossMeters * inverseCell;
    const int2 baseCell = int2(floor(gridCoordinate));
    float maximumBarchanMeters = 0.0;

    [unroll]
    for (int cellOffsetY = -1; cellOffsetY <= 1; ++cellOffsetY) {
        [unroll]
        for (int cellOffsetX = -1; cellOffsetX <= 1; ++cellOffsetX) {
            const int2 cellIndex = baseCell + int2(cellOffsetX, cellOffsetY);
            const float2 jitterUnit = hashLatticeCellUnitPair(cellIndex, seedSalt ^ 0x9B43u);
            const float occupancyRoll = hashLatticeCellUnit(cellIndex, seedSalt ^ 0x3E71u);
            if (occupancyRoll < 0.24) {
                continue;
            }
            const float2 centerMeters =
                (float2(cellIndex) + float2(0.18, 0.18) + jitterUnit * 0.64) * cellSpacingMeters;
            const float2 localOffset = alongCrossMeters - centerMeters;
            const float barchanScale = lerp(0.72, 1.22, hashLatticeCellUnit(cellIndex, seedSalt ^ 0xC19Du));
            const float halfWidthMeters = cellSpacingMeters * 0.38 * barchanScale;
            const float lengthMeters = cellSpacingMeters * 0.44 * barchanScale;

            const float normalizedCross = localOffset.y / max(halfWidthMeters, 40.0);
            const float crossAbs = abs(normalizedCross);
            if (crossAbs >= 1.05) {
                continue;
            }
            const float hornEnvelope = saturate(1.0 - crossAbs * crossAbs);
            const float hornAdvanceMeters = (crossAbs * crossAbs) * lengthMeters * 0.86;
            const float shiftedAlong = (localOffset.x - hornAdvanceMeters) / max(lengthMeters, 40.0);

            float profile = 0.0;
            if (shiftedAlong >= -0.78 && shiftedAlong < 0.0) {
                const float stoss = (shiftedAlong + 0.78) / 0.78;
                profile = stoss * (1.36 - 0.36 * stoss);
            } else if (shiftedAlong >= 0.0 && shiftedAlong <= 0.32) {
                profile = 1.0 - (shiftedAlong / 0.32);
            }
            const float duneMeters = profile * pow(hornEnvelope, 0.80) * sandSupplyMeters * 0.68 * barchanScale;
            maximumBarchanMeters = max(maximumBarchanMeters, duneMeters);
        }
    }
    return maximumBarchanMeters;
}

float evaluateTabularDesertMesaMeters(float2 alongCrossMeters, float2 centerMeters, float2 halfExtentsMeters,
                                      float mesaHeightMeters, uint seedSalt) {
    const float2 warp = float2(
        evaluateSimplexNoiseWithGradient2D(alongCrossMeters * 0.0012, seedSalt).x,
        evaluateSimplexNoiseWithGradient2D(alongCrossMeters * 0.0012 + float2(3.7, -2.1), seedSalt ^ 0x6A3Bu).x) *
                        165.0;
    const float2 relative = abs(alongCrossMeters - centerMeters + warp) / max(halfExtentsMeters, float2(80.0, 80.0));
    const float roundedBoxDistance = length(max(relative - float2(0.55, 0.55), float2(0.0, 0.0)));
    const float baseWall = 1.0 - smoothstep(0.18, 0.52, roundedBoxDistance);
    const float caprockBench = 1.0 - smoothstep(0.04, 0.24, roundedBoxDistance);
    return (baseWall * 0.58 + caprockBench * 0.42) * mesaHeightMeters;
}

// Preset 6: Arid deflation basin with flat-topped upwind stratified mesas & streamlined yardangs, wide flat interdune
// playa corridors, isolated crescentic barchan dunes upwind, and sweeping ZERO-fold sinuous transverse mega-dunes.
void evaluateAridDeflationBasinAndSandSheet(float2 domainHorizontalMeters, MesoTectonicStratigraphyUniforms uniforms,
                                            out float elevationMetersOut, out float initialSandMetersOut,
                                            out float structuralSharpnessOut) {
    const uint seedSalt = uniforms.passModeDimensionSeedAndFlags.z;
    const float baseElevationMeters = uniforms.tectonicBaseSlopeAndAmplitude.x;
    const float regionalSlopeEast = uniforms.tectonicBaseSlopeAndAmplitude.y;
    const float regionalSlopeSouth = uniforms.tectonicBaseSlopeAndAmplitude.z;
    const float escarpmentHeightMeters = uniforms.tectonicTiltAndTrough.w;
    const float sandSupplyMeters = uniforms.basinFloorAndSandSupply.y;
    const float2 rawWind = uniforms.basinFloorAndSandSupply.zw;
    const float2 windUnit = rawWind / max(length(rawWind), 1.0e-4);
    const float2 crossWindUnit = float2(-windUnit.y, windUnit.x);
    const float duneWavelengthMeters = max(uniforms.duneWavelengthAndWaterDatum.x, 120.0);

    const float alongWindMeters = dot(domainHorizontalMeters, windUnit);
    const float crossWindMeters = dot(domainHorizontalMeters, crossWindUnit);
    const float2 alongCrossMeters = float2(alongWindMeters, crossWindMeters);

    // 1. Crisp flat-topped stratified upwind desert escarpment & tabular rock mesas / yardangs on NW rim.
    const float rimEdgeWarp =
        evaluateSimplexFractalNoise2D(float2(crossWindMeters * 0.00026, 1.7), 3u, seedSalt ^ 0x24C1u) * 720.0;
    const float upwindEdgeMeters = -2850.0 + rimEdgeWarp;
    const float backPlateauMask =
        1.0 - smoothstep(upwindEdgeMeters - 135.0, upwindEdgeMeters + 135.0, alongWindMeters);
    const float lowerTerraceStep =
        1.0 - smoothstep(upwindEdgeMeters + 140.0, upwindEdgeMeters + 420.0, alongWindMeters);
    const float upwindPlateauScour =
        evaluateSimplexFractalNoise2D(float2(alongWindMeters * 0.00055, crossWindMeters * 0.0014), 3u, seedSalt ^ 0x61D9u) *
        24.0 * backPlateauMask;
    const float upwindPlateauHeight =
        (backPlateauMask * 0.72 + lowerTerraceStep * 0.28) * escarpmentHeightMeters + upwindPlateauScour;

    float mesaOutcropMeters = 0.0;
    mesaOutcropMeters = max(mesaOutcropMeters, evaluateTabularDesertMesaMeters(
        alongCrossMeters, float2(-2150.0, -1650.0), float2(780.0, 360.0), 132.0, seedSalt ^ 0x1145u));
    mesaOutcropMeters = max(mesaOutcropMeters, evaluateTabularDesertMesaMeters(
        alongCrossMeters, float2(-1850.0, 920.0), float2(860.0, 310.0), 124.0, seedSalt ^ 0x2279u));
    mesaOutcropMeters = max(mesaOutcropMeters, evaluateTabularDesertMesaMeters(
        alongCrossMeters, float2(-2350.0, 2550.0), float2(680.0, 280.0), 108.0, seedSalt ^ 0x33A3u));

    const float bedrockFloorMeters =
        baseElevationMeters + domainHorizontalMeters.x * regionalSlopeEast +
        domainHorizontalMeters.y * regionalSlopeSouth +
        evaluateSimplexNoiseWithGradient2D(domainHorizontalMeters * 0.00018, seedSalt ^ 0x19B3u).x * 3.0;
    const float rockOutcropHeightMeters = max(upwindPlateauHeight, mesaOutcropMeters);
    const float bedrockElevationMeters = bedrockFloorMeters + rockOutcropHeightMeters;
    const float rockExclusionMask = 1.0 - smoothstep(12.0, 52.0, rockOutcropHeightMeters);

    // 2. Smooth upwind-to-downwind sand supply gradient: wide playa + isolated barchans -> sinuous transverse erg.
    const float ergRamp = smoothstep(upwindEdgeMeters + 1150.0, upwindEdgeMeters + 4050.0, alongWindMeters);
    const float lateralSupply =
        evaluateSimplexNoiseWithGradient2D(domainHorizontalMeters * 0.00017 + float2(2.7, -1.9), seedSalt ^ 0x47E5u).x *
            0.22 +
        0.78;
    const float ergSupplyFactor = saturate(ergRamp * lateralSupply) * rockExclusionMask;

    // 3. Monotonic, ZERO-fold sinuous transverse mega-dune chains!
    // Crucial monotonic warp bound: |d(warp)/d(along)| < 0.42 strictly guarantees monotonic phase with ZERO X-fold cusps!
    const float crossWarpPrimary =
        evaluateSimplexNoiseWithGradient2D(float2(alongWindMeters * 0.00011, crossWindMeters * 0.00034),
                                           seedSalt ^ 0xA21Bu)
            .x *
        duneWavelengthMeters * 0.82;
    const float crossWarpSecondary =
        evaluateSimplexNoiseWithGradient2D(float2(alongWindMeters * 0.00019 + 3.1, crossWindMeters * 0.00072 - 2.3),
                                           seedSalt ^ 0xC43Du)
            .x *
        duneWavelengthMeters * 0.30;
    const float continuousPhaseRadians =
        ((alongWindMeters + crossWarpPrimary + crossWarpSecondary) / duneWavelengthMeters) * 6.283185307;

    // Wide open flat interdune playa corridors with bold organic crest peak-and-saddle height variation.
    const float troughThreshold = lerp(0.32, 0.18, ergSupplyFactor);
    const float crestSaddleAmplitude =
        0.44 + 0.56 * (evaluateSimplexNoiseWithGradient2D(
                           float2(alongWindMeters * 0.00024, crossWindMeters * 0.00058), seedSalt ^ 0xF127u)
                           .x *
                           0.5 +
                       0.5);
    const float transverseWave =
        evaluateSmoothAsymmetricDuneWave(continuousPhaseRadians, troughThreshold) * crestSaddleAmplitude;
    const float transverseDuneMeters =
        transverseWave * sandSupplyMeters * (0.52 + 0.76 * ergSupplyFactor) * smoothstep(0.24, 0.70, ergSupplyFactor);

    // 4. Crisp isolated crescentic barchan dunes marching cleanly across the wide upwind/midground flat playa!
    const float barchanZoneMask =
        smoothstep(upwindEdgeMeters + 220.0, upwindEdgeMeters + 920.0, alongWindMeters) *
        (1.0 - smoothstep(0.42, 0.78, ergSupplyFactor)) * rockExclusionMask;
    const float barchanMeters =
        evaluateIsolatedBarchanFieldMeters(alongCrossMeters, duneWavelengthMeters * 1.38, sandSupplyMeters, seedSalt) *
        barchanZoneMask;

    const float totalSandMeters = evaluateSmoothMaximumZeroPreserving(transverseDuneMeters, barchanMeters, 6.0);
    elevationMetersOut = max(bedrockElevationMeters + totalSandMeters, 24.0);
    initialSandMetersOut = totalSandMeters;
    structuralSharpnessOut = saturate(smoothstep(18.0, 62.0, rockOutcropHeightMeters));
}
