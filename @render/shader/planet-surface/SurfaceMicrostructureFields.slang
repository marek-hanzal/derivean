// Analytical procedural microstructure field primitives with exact spatial derivatives for triplanar geological
// relief: Nyquist wavelength band-limiting, rebase-invariant continuous multi-octave 3D rock ribs and smooth
// chiseled crag relief (zero polygonal Voronoi mosaic tiles or contour loops), 3-tier stratigraphic bedding ledges,
// anisotropic wind-sculpted sastrugi/sand grain, and Nyquist-gated sunlit ice-crystal micro-glints.
// References: Perlin (2002); Quilez (2020); Jarzynski & Olano (2020) (docs/credits.md).
#pragma once

#include "planet-surface/SurfaceNoisePrimitives.slang"

float evaluateNyquistAttenuationWeight(float wavelengthMeters, float pixelFootprintMeters) {
    return 1.0 - smoothstep(0.20 * wavelengthMeters, 0.52 * wavelengthMeters, pixelFootprintMeters);
}

// Evaluates rebase-invariant 3D quintic gradient noise with spatial derivative scaled to exact 1/meter units.
float4 sampleMetricOctaveThreeDimensional(uint3 biasedVoxelCell, float3 voxelFraction, float cellsPerMeter,
                                          uint numerator, uint shiftBits, uint3 seedSalt) {
    const float4 latticeSample =
        evaluateRebaseInvariantOctaveThreeDimensional(biasedVoxelCell, voxelFraction, numerator, shiftBits, seedSalt);
    const float frequencyPerMeter = (float(numerator) / float(1u << shiftBits)) * cellsPerMeter;
    return float4(latticeSample.x, latticeSample.yzw * frequencyPerMeter);
}

// Evaluates rebase-invariant 3D quintic gradient noise with optional power-of-two vertical elongation
// (verticalStretchShift = 0: isotropic, 1: 2x taller vertical rock ribs) and continuous 3D domain warp.
float4 sampleAnisotropicRockOctaveThreeDimensional(
    uint3 biasedVoxelCell, float3 voxelFraction, float cellsPerMeter, uint numerator, uint shiftBits,
    uint verticalStretchShift, float3 warpOffsetLattice, uint3 seedSalt
) {
    const uint verticalMask = (1u << verticalStretchShift) - 1u;
    const float verticalScale = 1.0 / float(1u << verticalStretchShift);
    const uint3 scaledVoxelCell =
        uint3(biasedVoxelCell.x, biasedVoxelCell.y >> verticalStretchShift, biasedVoxelCell.z);
    const float3 scaledVoxelFraction = float3(
        voxelFraction.x, (float(biasedVoxelCell.y & verticalMask) + voxelFraction.y) * verticalScale, voxelFraction.z);

    uint3 baseCell;
    float3 offset;
    resolveDyadicRationalCell(scaledVoxelCell, scaledVoxelFraction, numerator, shiftBits, seedSalt, baseCell, offset);
    const float4 latticeSample = evaluateQuinticGradientNoiseThreeDimensional(baseCell, offset + warpOffsetLattice);
    const float frequencyPerMeter = (float(numerator) / float(1u << shiftBits)) * cellsPerMeter;
    return float4(
        latticeSample.x,
        latticeSample.y * frequencyPerMeter,
        latticeSample.z * (frequencyPerMeter * verticalScale),
        latticeSample.w * frequencyPerMeter);
}

// Accumulates one smooth continuous 3D folded rock crag octave (C-infinity smooth abs fold, zero Voronoi polygons).
void accumulateFoldedRockOctave(
    float4 rockField, float bandWeight, float foldSoftness, float waveShare, float heightScale,
    float metricReliefMeters, float toneScale, inout float heightAccumulated, inout float3 gradientAccumulated,
    inout float rockToneAccumulated
) {
    const float smoothFold = sqrt(rockField.x * rockField.x + foldSoftness);
    const float foldedValue = 0.52 - smoothFold;
    const float3 foldedGradient = (-rockField.x / smoothFold) * rockField.yzw;
    const float foldShare = 1.0 - waveShare;
    const float combinedHeight = rockField.x * waveShare + foldedValue * foldShare;
    const float3 combinedGradient = rockField.yzw * waveShare + foldedGradient * foldShare;

    heightAccumulated += combinedHeight * (heightScale * bandWeight);
    gradientAccumulated += combinedGradient * (metricReliefMeters * bandWeight);
    rockToneAccumulated += combinedHeight * (toneScale * bandWeight);
}

// Evaluates continuous multi-octave 3D vertical rock ribs and fine chiseled crag micro-relief across steep faces.
void accumulateContinuousRockRelief(
    float cleavageGate, uint3 biasedVoxelCell, float3 voxelFraction, float cellsPerMeter,
    float isotropicFootprintMeters, float4 macroField, float macroBandWeight, float4 mediumFieldPrimary,
    float mediumBandWeight, inout float heightAccumulated, inout float3 gradientAccumulated,
    inout float rockToneAccumulated
) {
    const float macroRockWeight = evaluateNyquistAttenuationWeight(2.67, isotropicFootprintMeters) * cleavageGate;
    const float fineRockWeight = evaluateNyquistAttenuationWeight(0.89, isotropicFootprintMeters) * cleavageGate;
    if (macroRockWeight <= 1.0e-3 && fineRockWeight <= 1.0e-3) {
        return;
    }
    if (macroRockWeight > 1.0e-3) {
        const float3 macroWarp = float3(
            macroField.x,
            mediumFieldPrimary.x * 0.45,
            macroField.w * 14.0) * (0.28 * macroBandWeight);
        const float4 ribField = sampleAnisotropicRockOctaveThreeDimensional(
            biasedVoxelCell, voxelFraction, cellsPerMeter, 3u, 5u, 1u, macroWarp, uint3(701u, 1217u, 1879u));
        accumulateFoldedRockOctave(
            ribField, macroRockWeight, 0.05, 0.50, 0.14, 3.60, 0.14,
            heightAccumulated, gradientAccumulated, rockToneAccumulated);
    }
    if (fineRockWeight > 1.0e-3) {
        const float3 fineWarp = float3(
            mediumFieldPrimary.x,
            macroField.x * 0.35,
            mediumFieldPrimary.w * 2.5) * (0.22 * mediumBandWeight);
        const float4 cragField = sampleAnisotropicRockOctaveThreeDimensional(
            biasedVoxelCell, voxelFraction, cellsPerMeter, 9u, 5u, 0u, fineWarp, uint3(1307u, 2243u, 3169u));
        accumulateFoldedRockOctave(
            cragField, fineRockWeight, 0.07, 0.55, 0.09, 0.74, 0.08,
            heightAccumulated, gradientAccumulated, rockToneAccumulated);
    }
}

void accumulateStratigraphicBeddingField(
    float beddingAnisotropy, float beddingExposureShare, float stratigraphicHeightMeters,
    float3 stratigraphicGradientDirectionChart, float stratigraphicBandPhase, float4 macroField, float macroBandWeight,
    float4 mediumFieldPrimary, float mediumBandWeight, float stratigraphicFootprintMeters,
    inout float heightAccumulated, inout float3 gradientAccumulated, out float beddingAlbedoSignalOut,
    out float beddingCavitySignalOut
) {
    beddingAlbedoSignalOut = 0.0;
    beddingCavitySignalOut = 0.0;
    if (beddingAnisotropy <= 0.04) {
        return;
    }
    const float strataWarpMeters =
        2.8 * macroField.x * macroBandWeight + 0.45 * mediumFieldPrimary.x * mediumBandWeight;
    const float3 strataWarpGradient =
        2.8 * macroField.yzw * macroBandWeight + 0.45 * mediumFieldPrimary.yzw * mediumBandWeight;
    const float warpedElevationMeters = stratigraphicHeightMeters + strataWarpMeters;
    const float wallBeddingStrength = beddingAnisotropy * beddingExposureShare;

    const float macroStrataNyquist = evaluateNyquistAttenuationWeight(9.5, stratigraphicFootprintMeters);
    const float mesoStrataNyquist = evaluateNyquistAttenuationWeight(2.4, stratigraphicFootprintMeters);
    const float fineStrataNyquist = evaluateNyquistAttenuationWeight(0.52, stratigraphicFootprintMeters);

    float strataValue = 0.0;
    float strataVerticalSlope = 0.0;
    if (macroStrataNyquist > 1.0e-3) {
        const float2 macroBed = evaluateStratigraphicBedProfileOneDimensional(warpedElevationMeters, 9.5, 41u);
        strataValue += macroBed.x * 0.52 * macroStrataNyquist;
        strataVerticalSlope += macroBed.y * 1.65 * macroStrataNyquist;
    }
    if (mesoStrataNyquist > 1.0e-3) {
        const float2 mesoBed = evaluateStratigraphicBedProfileOneDimensional(warpedElevationMeters, 2.4, 157u);
        strataValue += mesoBed.x * 0.32 * mesoStrataNyquist;
        strataVerticalSlope += mesoBed.y * 0.62 * mesoStrataNyquist;
    }
    if (fineStrataNyquist > 1.0e-3) {
        const float2 fineBed = evaluateStratigraphicBedProfileOneDimensional(warpedElevationMeters, 0.52, 389u);
        strataValue += fineBed.x * 0.14 * fineStrataNyquist;
        strataVerticalSlope += fineBed.y * 0.18 * fineStrataNyquist;
    }

    const float3 bedGradient = (stratigraphicGradientDirectionChart + strataWarpGradient * 0.25) * strataVerticalSlope;
    heightAccumulated += strataValue * (0.20 * wallBeddingStrength);
    gradientAccumulated += bedGradient * wallBeddingStrength;
    beddingAlbedoSignalOut = strataValue * wallBeddingStrength;
    beddingCavitySignalOut = (1.0 - smoothstep(-0.58, 0.12, strataValue)) * wallBeddingStrength * 0.45;
}

// Organic wind-sculpted sastrugi and sand drift relief using non-periodic wind-stretched 3D gradient noise
// (eliminates artificial corduroy scanlines while preserving natural wind-oriented dune and snow ripples).
void accumulateAnisotropicWindDriftField(
    float directionalRippleWeight, float horizontalPlaneTriplanarWeight, float3 materialCoordinatesMeters,
    float4 macroField, float macroBandWeight, float horizontalFootprintMeters,
    inout float heightAccumulated, inout float3 gradientAccumulated, inout float clastCavitySignal
) {
    if (directionalRippleWeight <= 0.04) {
        return;
    }
    const float driftStrength = directionalRippleWeight * (0.20 + 0.80 * horizontalPlaneTriplanarWeight);
    const float2 windAlongAxis = float2(0.8480481, 0.5299193);
    const float2 windAcrossAxis = float2(-0.5299193, 0.8480481);
    const float alongMeters = dot(materialCoordinatesMeters.xz, windAlongAxis);
    const float acrossMeters = dot(materialCoordinatesMeters.xz, windAcrossAxis);

    const float sastrugiNyquist = evaluateNyquistAttenuationWeight(6.0, horizontalFootprintMeters);
    if (sastrugiNyquist > 1.0e-3) {
        const float3 stretchedCoordinate = float3(
            alongMeters * 0.065 + 0.45 * macroField.x * macroBandWeight,
            materialCoordinatesMeters.y * 0.08,
            acrossMeters * 0.24);
        const float4 driftSample =
            evaluateQuinticGradientNoiseThreeDimensional(uint3(0x20000123u, 0x20000457u, 0x20000899u), stretchedCoordinate);
        const float2 planeSlope = windAlongAxis * (driftSample.y * 0.065) + windAcrossAxis * (driftSample.w * 0.24);
        heightAccumulated += driftSample.x * (0.16 * driftStrength * sastrugiNyquist);
        gradientAccumulated += float3(planeSlope.x, 0.0, planeSlope.y) * (1.25 * driftStrength * sastrugiNyquist);
        clastCavitySignal += (1.0 - smoothstep(-0.55, 0.15, driftSample.x)) * driftStrength * sastrugiNyquist * 0.24;
    }
    const float fineRippleNyquist = evaluateNyquistAttenuationWeight(0.45, horizontalFootprintMeters);
    if (fineRippleNyquist > 1.0e-3) {
        const float3 fineCoordinate = float3(alongMeters * 0.55, materialCoordinatesMeters.y * 0.35, acrossMeters * 2.40);
        const float4 fineSample =
            evaluateQuinticGradientNoiseThreeDimensional(uint3(0x20000311u, 0x20000733u, 0x20000B77u), fineCoordinate);
        const float2 fineSlope = windAlongAxis * (fineSample.y * 0.55) + windAcrossAxis * (fineSample.w * 2.40);
        heightAccumulated += fineSample.x * (0.09 * driftStrength * fineRippleNyquist);
        gradientAccumulated += float3(fineSlope.x, 0.0, fineSlope.y) * (0.085 * driftStrength * fineRippleNyquist);
    }
}

float evaluateSnowCrystalSparkleSignal(float crystalSparkleStrength, float3 materialCoordinatesMeters,
                                       uint4 surfaceGrid, float3 viewDirectionChartUnit,
                                       float horizontalFootprintMeters) {
    if (crystalSparkleStrength <= 1.0e-3) {
        return 0.0;
    }
    const float sparkleBandFade = evaluateNyquistAttenuationWeight(0.32, horizontalFootprintMeters);
    if (sparkleBandFade <= 1.0e-3) {
        return 0.0;
    }
    const float3 crystalLatticePosition = materialCoordinatesMeters * 9.5 + viewDirectionChartUnit * 0.42;
    const uint3 crystalCell =
        asuint(int3(floor(crystalLatticePosition))) + uint3(surfaceGrid.x * 3u, 0x20000000u, surfaceGrid.y * 3u);
    const float crystalRandom = surfaceGrainHash(crystalCell);
    return smoothstep(0.84, 0.992, crystalRandom) * crystalSparkleStrength * sparkleBandFade;
}
