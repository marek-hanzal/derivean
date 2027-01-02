// Rebase-invariant 2-octave Perlin (2002) quintic gradient micro-capillary wavelets with Jarzynski & Olano (2020)
// PCG2D hashing and Vlachos (2010) dual-phase flow mapping along authoritative horizontal water velocity, plus
// symmetric +-37 deg wind-driven spreading outside the local shallow-water patch (Cox & Munk 1954; Toksvig 2005;
// docs/credits.md).
#pragma once

#include "world/OctahedralNormalEncoding.slang"

static const float2 microCapillaryUnitGradients[16] = {
    float2(1.0000000, 0.0000000), float2(0.9238795, 0.3826834), float2(0.7071068, 0.7071068), float2(0.3826834, 0.9238795),
    float2(0.0000000, 1.0000000), float2(-0.3826834, 0.9238795), float2(-0.7071068, 0.7071068), float2(-0.9238795, 0.3826834),
    float2(-1.0000000, 0.0000000), float2(-0.9238795, -0.3826834), float2(-0.7071068, -0.7071068), float2(-0.3826834, -0.9238795),
    float2(0.0000000, -1.0000000), float2(0.3826834, -0.9238795), float2(0.7071068, -0.7071068), float2(0.9238795, -0.3826834),
};

// Jarzynski & Olano (2020) PCG2D integer hash selecting an isotropic 16-direction unit gradient (zero trig calls).
float2 sampleMicroCapillaryUnitGradient(uint2 latticeCell) {
    uint2 hashState = latticeCell * 1664525u + 1013904223u;
    hashState.x += hashState.y * 1664525u;
    hashState.y += hashState.x * 1664525u;
    hashState ^= hashState >> 16u;
    hashState.x += hashState.y * 1664525u;
    hashState.y += hashState.x * 1664525u;
    hashState ^= hashState >> 16u;
    return microCapillaryUnitGradients[hashState.x & 15u];
}

// Analytical derivative of C2-continuous Perlin (2002) 2D quintic gradient noise (RMS ||grad N|| = 0.883306).
float2 evaluateQuinticGradientNoiseDerivative(uint2 baseCell, float2 cellOffset, uint latticeMask) {
    const float2 offsetFloor = floor(cellOffset);
    const uint2 cellOrigin = baseCell + asuint(int2(offsetFloor));
    const float2 localFraction = cellOffset - offsetFloor;
    const uint2 maskVector = uint2(latticeMask, latticeMask);
    const float2 gradientLowLow = sampleMicroCapillaryUnitGradient(cellOrigin & maskVector);
    const float2 gradientHighLow = sampleMicroCapillaryUnitGradient((cellOrigin + uint2(1u, 0u)) & maskVector);
    const float2 gradientLowHigh = sampleMicroCapillaryUnitGradient((cellOrigin + uint2(0u, 1u)) & maskVector);
    const float2 gradientHighHigh = sampleMicroCapillaryUnitGradient((cellOrigin + uint2(1u, 1u)) & maskVector);
    const float dotLowLow = dot(gradientLowLow, localFraction);
    const float dotHighLow = dot(gradientHighLow, localFraction - float2(1.0, 0.0));
    const float dotLowHigh = dot(gradientLowHigh, localFraction - float2(0.0, 1.0));
    const float dotHighHigh = dot(gradientHighHigh, localFraction - float2(1.0, 1.0));
    const float2 fadeWeights =
        localFraction * localFraction * localFraction * (localFraction * (6.0 * localFraction - 15.0) + 10.0);
    const float2 fadeDerivatives =
        30.0 * localFraction * localFraction * (localFraction - 1.0) * (localFraction - 1.0);
    const float2 blendedGradient = lerp(lerp(gradientLowLow, gradientHighLow, fadeWeights.x),
                                        lerp(gradientLowHigh, gradientHighHigh, fadeWeights.x), fadeWeights.y);
    const float bilinearCrossTerm = dotLowLow - dotHighLow - dotLowHigh + dotHighHigh;
    return blendedGradient + fadeDerivatives * float2((dotHighLow - dotLowLow) + fadeWeights.y * bilinearCrossTerm,
                                                      (dotLowHigh - dotLowLow) + fadeWeights.x * bilinearCrossTerm);
}

float2 evaluateTwoOctaveMicroCapillarySlope(uint2 primaryCellOrigin, float2 primaryCellOffset,
                                            uint2 secondaryCellOrigin, float2 secondaryCellOffset,
                                            float2 primaryShiftCells, float2 secondaryShiftCells) {
    const float2 primaryShiftFloor = floor(primaryShiftCells);
    const float2 primaryDerivative = evaluateQuinticGradientNoiseDerivative(
        primaryCellOrigin - asuint(int2(primaryShiftFloor)),
        primaryCellOffset - (primaryShiftCells - primaryShiftFloor), 0x0FFFFFFFu);
    const float2 secondaryShiftFloor = floor(secondaryShiftCells);
    const float2 secondaryRotatedDerivative = evaluateQuinticGradientNoiseDerivative(
        secondaryCellOrigin - asuint(int2(secondaryShiftFloor)),
        secondaryCellOffset - (secondaryShiftCells - secondaryShiftFloor), 0x07FFFFFFu);
    const float2 secondaryDerivative = float2(
        0.80 * secondaryRotatedDerivative.x + 0.60 * secondaryRotatedDerivative.y,
        -0.60 * secondaryRotatedDerivative.x + 0.80 * secondaryRotatedDerivative.y);
    return primaryDerivative * 0.04166 + secondaryDerivative * 0.03125;
}

// Physically gated rebase-invariant 2-octave micro-capillary wavelets (~0.235 m and 37-deg rotated ~0.107 m,
// Cox & Munk 1954 clean-water RMS slope 0.046 rad, variance 0.002116). Calm sheltered water returns early
// (preserving mirror-calm dielectric Fresnel); moving water advects via Vlachos (2010) dual-phase flow mapping
// strictly along waterVelocityChartMetersPerSecond; open far-field wind-seas advect along dominantWindChartUnit
// with symmetric +-37 deg cross-wave spreading and zero world-axis bias.
void applySubVoxelAtmosphericMicroCapillaryWavelets(
    uint2 originCells, float2 localChartMeters, float metersPerCell, float elapsedSeconds, float eyeDistanceMeters,
    float atmospherePressureScale, float shorelineContactOcclusion, float localWaveExposure,
    float significantWaveHeightMeters, float2 dominantWindChartUnit, float2 waterVelocityChartMetersPerSecond,
    float3 radialUpUnit, float3 viewDirectionUnit, inout float3 waterNormalUnitInOut,
    inout float unresolvedSlopeVarianceInOut) {
    const float currentSpeedMetersPerSecond = length(waterVelocityChartMetersPerSecond);
    const float windCapillaryDrive = saturate(localWaveExposure) * smoothstep(0.0, 0.15, atmospherePressureScale) *
                                     smoothstep(0.02, 0.25, significantWaveHeightMeters);
    const float currentCapillaryDrive = smoothstep(0.08, 0.85, currentSpeedMetersPerSecond);
    const float microCapillaryGate =
        max(windCapillaryDrive, 0.70 * currentCapillaryDrive) * (1.0 - 0.50 * saturate(shorelineContactOcclusion));
    if (microCapillaryGate <= 1.0e-4) {
        return;
    }
    const float resolveWeight = 1.0 - smoothstep(6.0, 24.0, eyeDistanceMeters);
    const float gatedTotalVariance = 0.002116 * (microCapillaryGate * microCapillaryGate);
    unresolvedSlopeVarianceInOut += gatedTotalVariance * max(1.0 - resolveWeight * resolveWeight, 0.0);
    if (resolveWeight <= 1.0e-4) {
        return;
    }

    const float safeMetersPerCell = max(metersPerCell, 1.0e-4);
    const float2 localVoxelCells = localChartMeters / safeMetersPerCell;
    const float2 localVoxelFloor = floor(localVoxelCells);
    const float2 localVoxelFraction = localVoxelCells - localVoxelFloor;
    const uint2 globalVoxelCell = originCells + asuint(int2(localVoxelFloor));
    // Exact integer multiple of capillaryFlowPeriodSeconds (2.0 s) so flow phase never jumps at wrap boundaries.
    const float wrappedElapsedSeconds = elapsedSeconds - floor(elapsedSeconds * (1.0 / 16380.0)) * 16380.0;

    // Octave 1 (~0.235 m = 16/17 voxel) and Octave 2 (~0.107 m, Pythagorean +37 deg rotation): exact dyadic splits.
    const uint2 primaryQuotient = globalVoxelCell >> 4u;
    const uint2 primaryRemainder = globalVoxelCell & 15u;
    const uint2 primaryCellOrigin = primaryQuotient * 17u + ((primaryRemainder * 17u) >> 4u);
    const float2 primaryCellOffset =
        float2((primaryRemainder * 17u) & 15u) * (1.0 / 16.0) + localVoxelFraction * (17.0 / 16.0);

    const uint2 secondaryQuotient = globalVoxelCell >> 5u;
    const uint2 secondaryRemainder = globalVoxelCell & 31u;
    const uint secondaryBiasedEast = uint(60 * int(secondaryRemainder.x) - 45 * int(secondaryRemainder.y) + 1408);
    const uint secondarySouthValue = 45u * secondaryRemainder.x + 60u * secondaryRemainder.y;
    const uint2 secondaryCellOrigin =
        uint2(60u * secondaryQuotient.x - 45u * secondaryQuotient.y + ((secondaryBiasedEast >> 5u) - 44u),
              45u * secondaryQuotient.x + 60u * secondaryQuotient.y + (secondarySouthValue >> 5u)) +
        uint2(17389u, 42193u);
    const float2 secondaryCellOffset =
        float2(secondaryBiasedEast & 31u, secondarySouthValue & 31u) * (1.0 / 32.0) +
        float2(60.0 * localVoxelFraction.x - 45.0 * localVoxelFraction.y,
               45.0 * localVoxelFraction.x + 60.0 * localVoxelFraction.y) *
            (1.0 / 32.0);

    const float primaryCellsPerMeter = 17.0 / (16.0 * safeMetersPerCell);
    const float secondaryCellsPerMeter = 75.0 / (32.0 * safeMetersPerCell);
    const float currentAdvectionBlend = smoothstep(0.05, 0.15, currentSpeedMetersPerSecond);
    float2 windMicroSlope = float2(0.0, 0.0);
    if (currentAdvectionBlend < 1.0 - 1.0e-4) {
        const float windLength = length(dominantWindChartUnit);
        const float2 windUnit = windLength > 1.0e-5 ? (dominantWindChartUnit / windLength) : float2(1.0, 0.0);
        // Symmetric +-37 deg spreading around windUnit: Octave 1 moves along +37 deg; Octave 2 moves along -37 deg
        // (mapping directly to windUnit inside Octave 2's +37 deg rotated lattice with zero world-axis bias).
        const float2 windPlus37Unit =
            float2(0.80 * windUnit.x - 0.60 * windUnit.y, 0.60 * windUnit.x + 0.80 * windUnit.y);
        windMicroSlope = evaluateTwoOctaveMicroCapillarySlope(
            primaryCellOrigin, primaryCellOffset, secondaryCellOrigin, secondaryCellOffset,
            windPlus37Unit * (wrappedElapsedSeconds * 0.16 * primaryCellsPerMeter),
            windUnit * (wrappedElapsedSeconds * 0.11 * secondaryCellsPerMeter));
    }
    float2 flowMicroSlope = float2(0.0, 0.0);
    if (currentAdvectionBlend > 1.0e-4) {
        static const float capillaryFlowPeriodSeconds = 2.0;
        const float flowCycle = wrappedElapsedSeconds / capillaryFlowPeriodSeconds;
        const float phaseZero = frac(flowCycle);
        const float phaseOne = frac(flowCycle + 0.5);
        const float phaseBlend = abs(2.0 * phaseZero - 1.0);
        const float2 shiftMetersZero =
            waterVelocityChartMetersPerSecond * ((phaseZero - 0.5) * capillaryFlowPeriodSeconds);
        const float2 shiftMetersOne =
            waterVelocityChartMetersPerSecond * ((phaseOne - 0.5) * capillaryFlowPeriodSeconds);
        const float2 secondaryShiftZero = float2(0.80 * shiftMetersZero.x - 0.60 * shiftMetersZero.y,
                                                 0.60 * shiftMetersZero.x + 0.80 * shiftMetersZero.y);
        const float2 secondaryShiftOne = float2(0.80 * shiftMetersOne.x - 0.60 * shiftMetersOne.y,
                                                0.60 * shiftMetersOne.x + 0.80 * shiftMetersOne.y);
        const float2 slopeZero = evaluateTwoOctaveMicroCapillarySlope(
            primaryCellOrigin, primaryCellOffset, secondaryCellOrigin, secondaryCellOffset,
            shiftMetersZero * primaryCellsPerMeter, secondaryShiftZero * secondaryCellsPerMeter);
        const float2 slopeOne = evaluateTwoOctaveMicroCapillarySlope(
            primaryCellOrigin, primaryCellOffset, secondaryCellOrigin, secondaryCellOffset,
            shiftMetersOne * primaryCellsPerMeter, secondaryShiftOne * secondaryCellsPerMeter);
        flowMicroSlope = lerp(slopeZero, slopeOne, phaseBlend);
    }
    const float2 rawMicroSlope = lerp(windMicroSlope, flowMicroSlope, currentAdvectionBlend);

    const float2 microSlope = rawMicroSlope * (microCapillaryGate * resolveWeight);
    float3 tangentEastUnit;
    float3 tangentSouthUnit;
    buildSafeChartCurvedTangentBasis(radialUpUnit, tangentEastUnit, tangentSouthUnit);
    float3 perturbedNormal =
        normalize(waterNormalUnitInOut - (microSlope.x * tangentEastUnit + microSlope.y * tangentSouthUnit));
    perturbedNormal =
        dot(perturbedNormal, radialUpUnit) < 0.25 ? normalize(lerp(perturbedNormal, radialUpUnit, 0.5)) : perturbedNormal;
    const float normalDotView = dot(perturbedNormal, viewDirectionUnit);
    waterNormalUnitInOut = normalDotView < 0.02
        ? normalize(perturbedNormal + viewDirectionUnit * (0.02 - normalDotView))
        : perturbedNormal;
}
