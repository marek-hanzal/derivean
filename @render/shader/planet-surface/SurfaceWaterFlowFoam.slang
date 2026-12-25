// Authoritative breaking-foam bubble-cluster shading driven strictly by unpacked SWE horizontal water velocity via
// Vlachos (2010) dual-phase flow mapping: advects along waterVelocityChart when speed > 0.08 m/s, and holds a
// stationary frothy bubble raft (advection = 0.0) when speed <= 0.08 m/s (Koepke 1984; docs/credits.md).
#pragma once

#include "planet-surface/SurfaceNoisePrimitives.slang"

static const float3 koepkeBreakingWhitecapFoamAlbedoRgb = float3(0.53, 0.56, 0.58);

// Exact dyadic rebase-invariant cellular foam lattice evaluation advected by a bounded local displacement
// (zero world-coordinate rotation aliasing across uint32 chart origin rebases).
float evaluateAdvectedCellularFoamSample(uint2 globalVoxelCell, float2 localVoxelFraction, uint voxelScaleShift,
                                         float metersPerVoxelCell, float2 shiftMetersChart, uint3 seedSalt) {
    const uint cellMask = (1u << voxelScaleShift) - 1u;
    const float inverseScale = 1.0 / float(1u << voxelScaleShift);
    const float2 baseFraction = (float2(globalVoxelCell & cellMask) + localVoxelFraction) * inverseScale;
    const float2 shiftCycles = shiftMetersChart * (inverseScale / max(metersPerVoxelCell, 1.0e-4));
    const float2 shiftFloor = floor(shiftCycles);
    const float2 shiftedFraction = baseFraction - (shiftCycles - shiftFloor);
    const float2 fractionFloor = floor(shiftedFraction);
    const uint2 finalCell = (globalVoxelCell >> voxelScaleShift) - asuint(int2(shiftFloor)) +
                            asuint(int2(fractionFloor)) + seedSalt.xz;
    const float2 finalFraction = shiftedFraction - fractionFloor;
    return evaluateScalarValueNoiseThreeDimensional(
        uint3(finalCell.x, seedSalt.y, finalCell.y), float3(finalFraction.x, 0.25, finalFraction.y));
}

void evaluateFlowMappedFoamClusterSample(uint2 globalVoxelCell, float2 localVoxelFraction, float metersPerVoxelCell,
                                         float2 shiftMetersChart, float broadFoamWeight, float fineFoamWeight,
                                         out float foamClusterDensityOut, out float fineBubbleAlphaOut) {
    const float broadSample = evaluateAdvectedCellularFoamSample(
        globalVoxelCell, localVoxelFraction, 3u, metersPerVoxelCell, shiftMetersChart, uint3(431u, 197u, 619u));
    const float mediumSample = evaluateAdvectedCellularFoamSample(
        globalVoxelCell, localVoxelFraction, 2u, metersPerVoxelCell, shiftMetersChart, uint3(257u, 461u, 733u));
    const float broadRaft = saturate(0.50 + 0.65 * broadSample);
    const float mediumPatch = saturate(0.50 + 0.65 * mediumSample);
    const float broadPattern = smoothstep(0.18, 0.88, broadRaft * 0.62 + mediumPatch * 0.38);
    foamClusterDensityOut = lerp(0.38, broadPattern, broadFoamWeight);
    const float broadLacingAlpha = lerp(0.84, 0.62 + 0.38 * broadPattern, broadFoamWeight);
    fineBubbleAlphaOut = 0.73 * broadLacingAlpha;
    if (fineFoamWeight > 1.0e-3) {
        const float fineSample = evaluateAdvectedCellularFoamSample(
            globalVoxelCell, localVoxelFraction, 1u, metersPerVoxelCell, shiftMetersChart, uint3(83u, 313u, 547u));
        const float fineFroth = saturate(0.50 + 0.65 * fineSample);
        const float porousFroth = smoothstep(0.14, 0.86, fineFroth);
        foamClusterDensityOut = lerp(
            foamClusterDensityOut, saturate(broadPattern * (0.62 + 0.56 * porousFroth) + 0.14 * porousFroth),
            fineFoamWeight);
        fineBubbleAlphaOut = lerp(0.73, 0.46 + 0.54 * porousFroth, fineFoamWeight) * broadLacingAlpha;
    }
}

float evaluateFlowMappedBreakingFoamCoverage(
    float breakingWhitecapFoamFraction, uint3 surfaceGrid, float2 surfaceChartMeters, float metersPerVoxelCell,
    float eyeDistanceMeters, float elapsedSeconds, float2 waterVelocityChartMetersPerSecond) {
    if (breakingWhitecapFoamFraction <= 1.0e-4) {
        return 0.0;
    }
    const float broadFoamWeight = 1.0 - smoothstep(140.0, 360.0, eyeDistanceMeters);
    const float fineFoamWeight = 1.0 - smoothstep(28.0, 95.0, eyeDistanceMeters);
    float foamClusterDensity = 0.38;
    float fineBubbleAlpha = 0.73 * 0.84;
    if (broadFoamWeight > 1.0e-3) {
        const float2 localVoxelCoordinates = surfaceChartMeters * max(float(surfaceGrid.z), 1.0);
        const float2 localVoxelFloor = floor(localVoxelCoordinates);
        const float2 localVoxelFraction = localVoxelCoordinates - localVoxelFloor;
        const uint2 globalVoxelCell =
            surfaceGrid.xy + asuint(int2(localVoxelFloor)) + uint2(0x40000000u, 0x40000000u);
        const float currentSpeedMetersPerSecond = length(waterVelocityChartMetersPerSecond);
        if (currentSpeedMetersPerSecond > 0.08) {
            static const float foamFlowPeriodSeconds = 2.5;
            // Exact integer multiple of both capillaryFlowPeriodSeconds (2.0 s) and foamFlowPeriodSeconds (2.5 s).
            const float wrappedElapsedSeconds = elapsedSeconds - floor(elapsedSeconds * (1.0 / 16380.0)) * 16380.0;
            const float flowCycle = wrappedElapsedSeconds / foamFlowPeriodSeconds;
            const float phaseZero = frac(flowCycle);
            const float phaseOne = frac(flowCycle + 0.5);
            const float phaseBlend = abs(2.0 * phaseZero - 1.0);
            const float2 effectiveFlowVelocity =
                waterVelocityChartMetersPerSecond * smoothstep(0.08, 0.16, currentSpeedMetersPerSecond);
            float foamDensityZero = 0.38;
            float fineAlphaZero = 0.73 * 0.84;
            float foamDensityOne = 0.38;
            float fineAlphaOne = 0.73 * 0.84;
            evaluateFlowMappedFoamClusterSample(
                globalVoxelCell, localVoxelFraction, metersPerVoxelCell,
                effectiveFlowVelocity * ((phaseZero - 0.5) * foamFlowPeriodSeconds), broadFoamWeight, fineFoamWeight,
                foamDensityZero, fineAlphaZero);
            evaluateFlowMappedFoamClusterSample(
                globalVoxelCell, localVoxelFraction, metersPerVoxelCell,
                effectiveFlowVelocity * ((phaseOne - 0.5) * foamFlowPeriodSeconds), broadFoamWeight, fineFoamWeight,
                foamDensityOne, fineAlphaOne);
            foamClusterDensity = lerp(foamDensityZero, foamDensityOne, phaseBlend);
            fineBubbleAlpha = lerp(fineAlphaZero, fineAlphaOne, phaseBlend);
        } else {
            evaluateFlowMappedFoamClusterSample(globalVoxelCell, localVoxelFraction, metersPerVoxelCell,
                                                float2(0.0, 0.0), broadFoamWeight, fineFoamWeight, foamClusterDensity,
                                                fineBubbleAlpha);
        }
    }
    const float breakingThreshold = lerp(0.76, 0.28, breakingWhitecapFoamFraction);
    const float thresholdHalfWidth = lerp(0.18, 0.24, breakingWhitecapFoamFraction);
    const float farFieldFoamAttenuation = lerp(0.58, 1.0, broadFoamWeight);
    return saturate(pow(breakingWhitecapFoamFraction, 1.05) *
                    smoothstep(breakingThreshold - thresholdHalfWidth, breakingThreshold + thresholdHalfWidth,
                               foamClusterDensity) *
                    fineBubbleAlpha * farFieldFoamAttenuation);
}
