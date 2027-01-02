// Rebase-invariant Vlachos (2010) dual-phase flow advection lattice, C2-quintic advected scalar/gradient octaves, and
// anisotropic directional current ripples with Toksvig (2005) roughness variance transfer for terrestrial fluid channels.
// References: Vlachos (2010); Toksvig (2005) (docs/credits.md).
#pragma once

#include "gpu-fluid/GpuFluidFlowMap.slang"
#include "world/OctahedralNormalEncoding.slang"
#include "world/SurfaceWaterMicroCapillary.slang"

struct TerrestrialAdvectedLattice {
    uint2 cellOrigin;
    float2 localCoordinate;
};

struct TerrestrialFlowPhaseState {
    uint2 globalVoxelCell;
    float2 localVoxelFraction;
    float2 flowUnit;
    float2 shiftZero;
    float2 shiftOne;
    float phaseBlend;
};

TerrestrialAdvectedLattice resolveTerrestrialAdvectedLattice(
    uint2 globalVoxelCell, float2 localVoxelFraction, uint voxelScaleShift, float metersPerVoxelCell,
    float2 shiftMetersChart, uint2 seedSalt
) {
    const uint cellMask = (1u << voxelScaleShift) - 1u;
    const float inverseScale = 1.0 / float(1u << voxelScaleShift);
    const float2 baseFraction = (float2(globalVoxelCell & cellMask) + localVoxelFraction) * inverseScale;
    const float2 shiftCycles = shiftMetersChart * (inverseScale / max(metersPerVoxelCell, 1.0e-4));
    const float2 shiftFloor = floor(shiftCycles);
    const float2 shiftedFraction = baseFraction - (shiftCycles - shiftFloor);
    const float2 fractionFloor = floor(shiftedFraction);
    TerrestrialAdvectedLattice lattice;
    lattice.cellOrigin = (globalVoxelCell >> voxelScaleShift) - asuint(int2(shiftFloor)) +
                         asuint(int2(fractionFloor)) + seedSalt;
    lattice.localCoordinate = shiftedFraction - fractionFloor;
    return lattice;
}

TerrestrialFlowPhaseState evaluateTerrestrialFlowPhaseState(
    uint2 originCells, float2 chartPositionMeters, float metersPerVoxelCell, float elapsedFlowSeconds,
    float flowPeriodSeconds, float2 flowDirectionChartUnit, float minimumAdvectionSpeedMetersPerSecond,
    float flowSpeedMetersPerSecond, uint2 cellOffsetSalt
) {
    const float safeMetersPerCell = max(metersPerVoxelCell, 1.0e-4);
    const float2 localVoxelCoordinates = chartPositionMeters / safeMetersPerCell;
    const float2 localVoxelFloor = floor(localVoxelCoordinates);
    const float directionLength = length(flowDirectionChartUnit);
    const float2 flowUnit = directionLength > 1.0e-4 ? (flowDirectionChartUnit / directionLength) : float2(1.0, 0.0);
    const float2 flowVelocityChart = flowUnit * max(flowSpeedMetersPerSecond, minimumAdvectionSpeedMetersPerSecond);
    const VlachosDualPhaseFlowWeights phaseWeights =
        evaluateVlachosDualPhaseFlowWeights(elapsedFlowSeconds, flowPeriodSeconds);

    TerrestrialFlowPhaseState state;
    state.globalVoxelCell = originCells + asuint(int2(localVoxelFloor)) + cellOffsetSalt;
    state.localVoxelFraction = localVoxelCoordinates - localVoxelFloor;
    state.flowUnit = flowUnit;
    state.shiftZero = flowVelocityChart * phaseWeights.timeOffsetZeroSeconds;
    state.shiftOne = flowVelocityChart * phaseWeights.timeOffsetOneSeconds;
    state.phaseBlend = phaseWeights.triangleBlendWeight;
    return state;
}

float evaluateTerrestrialAdvectedQuinticScalar(
    uint2 globalVoxelCell, float2 localVoxelFraction, uint voxelScaleShift, float metersPerVoxelCell,
    float2 shiftMetersChart, uint2 seedSalt
) {
    const TerrestrialAdvectedLattice lattice = resolveTerrestrialAdvectedLattice(
        globalVoxelCell, localVoxelFraction, voxelScaleShift, metersPerVoxelCell, shiftMetersChart, seedSalt);
    const float2 coordinate = lattice.localCoordinate;
    const float2 fadeWeights = coordinate * coordinate * coordinate * (coordinate * (6.0 * coordinate - 15.0) + 10.0);
    const float valueLowLow = dot(sampleMicroCapillaryUnitGradient(lattice.cellOrigin), coordinate);
    const float valueHighLow =
        dot(sampleMicroCapillaryUnitGradient(lattice.cellOrigin + uint2(1u, 0u)), coordinate - float2(1.0, 0.0));
    const float valueLowHigh =
        dot(sampleMicroCapillaryUnitGradient(lattice.cellOrigin + uint2(0u, 1u)), coordinate - float2(0.0, 1.0));
    const float valueHighHigh =
        dot(sampleMicroCapillaryUnitGradient(lattice.cellOrigin + uint2(1u, 1u)), coordinate - float2(1.0, 1.0));
    return lerp(lerp(valueLowLow, valueHighLow, fadeWeights.x), lerp(valueLowHigh, valueHighHigh, fadeWeights.x),
                fadeWeights.y);
}

float2 evaluateTerrestrialAdvectedSlopeOctave(
    uint2 globalVoxelCell, float2 localVoxelFraction, uint voxelScaleShift, float metersPerVoxelCell,
    float2 shiftMetersChart, uint2 seedSalt
) {
    const TerrestrialAdvectedLattice lattice = resolveTerrestrialAdvectedLattice(
        globalVoxelCell, localVoxelFraction, voxelScaleShift, metersPerVoxelCell, shiftMetersChart, seedSalt);
    return evaluateQuinticGradientNoiseDerivative(lattice.cellOrigin, lattice.localCoordinate, 0x0FFFFFFFu);
}

// Applies distance-preserving rebase-invariant dual-phase flow-advected current ripples along flowDirectionChartUnit,
// damped smoothly inside downstream obstacle wakes and modulated by outer-bend vs. inner point-bar energy.
void applyTerrestrialFlowCurrentNormals(
    uint2 originCells, float2 chartPositionMeters, float metersPerVoxelCell, float elapsedFlowSeconds,
    float eyeDistanceMeters, float flowSpeedMetersPerSecond, float surfaceSlopeCosine, float terrestrialAerationHint,
    float2 flowDirectionChartUnit, float3 radialUpUnit, float3 viewDirectionUnit, inout float3 fluidNormalUnitInOut,
    inout float unresolvedSlopeVarianceInOut, float downstreamWakeCalm = 0.0, float bendOuterThalwegFactor = 0.5,
    float channelFlowRegimeWeight = 1.0
) {
    const float slopeDrive = 1.0 - smoothstep(0.72, 0.96, surfaceSlopeCosine);
    const float speedDrive = smoothstep(0.08, 3.20, flowSpeedMetersPerSecond);
    const float rippleIntensity =
        saturate(max(0.20 * smoothstep(0.05, 0.45, flowSpeedMetersPerSecond),
                     max(0.85 * speedDrive, max(slopeDrive, 0.70 * terrestrialAerationHint)))) *
        saturate(channelFlowRegimeWeight);
    if (rippleIntensity <= 1.0e-4) {
        return;
    }

    const float wakeCalmScale = lerp(1.0, 0.28, saturate(downstreamWakeCalm));
    const float bendEnergyScale = lerp(0.72, 1.24, saturate(bendOuterThalwegFactor));
    const float targetRootMeanSquareSlope = lerp(0.032, 0.25, rippleIntensity) * wakeCalmScale * bendEnergyScale;
    const float fineResolveWeight = 1.0 - smoothstep(28.0, 95.0, eyeDistanceMeters);
    const float mediumResolveWeight = 1.0 - smoothstep(95.0, 260.0, eyeDistanceMeters);
    const float broadResolveWeight = 1.0 - smoothstep(320.0, 820.0, eyeDistanceMeters);
    const float resolvedFraction = 0.34 * (fineResolveWeight * fineResolveWeight) +
                                   0.38 * (mediumResolveWeight * mediumResolveWeight) +
                                   0.28 * (broadResolveWeight * broadResolveWeight);
    unresolvedSlopeVarianceInOut +=
        (targetRootMeanSquareSlope * targetRootMeanSquareSlope) * max(1.0 - resolvedFraction, 0.0);
    if (broadResolveWeight <= 1.0e-4) {
        return;
    }

    const float safeMetersPerCell = max(metersPerVoxelCell, 1.0e-4);
    const float flowPeriodSeconds = lerp(2.6, 1.5, saturate((flowSpeedMetersPerSecond - 0.5) / 3.5));
    const TerrestrialFlowPhaseState phase = evaluateTerrestrialFlowPhaseState(
        originCells, chartPositionMeters, safeMetersPerCell, elapsedFlowSeconds, flowPeriodSeconds,
        flowDirectionChartUnit, 0.15, flowSpeedMetersPerSecond, uint2(0x30000000u, 0x30000000u));

    float2 rawSlope = float2(0.0, 0.0);
    if (fineResolveWeight > 1.0e-4) {
        const float2 fineZero = evaluateTerrestrialAdvectedSlopeOctave(
            phase.globalVoxelCell, phase.localVoxelFraction, 1u, safeMetersPerCell, phase.shiftZero, uint2(701u, 1511u));
        const float2 fineOne = evaluateTerrestrialAdvectedSlopeOctave(
            phase.globalVoxelCell, phase.localVoxelFraction, 1u, safeMetersPerCell, phase.shiftOne, uint2(701u, 1511u));
        rawSlope += lerp(fineZero, fineOne, phase.phaseBlend) * (0.48 * fineResolveWeight);
    }
    if (mediumResolveWeight > 1.0e-4) {
        const float2 mediumZero = evaluateTerrestrialAdvectedSlopeOctave(
            phase.globalVoxelCell, phase.localVoxelFraction, 2u, safeMetersPerCell, phase.shiftZero, uint2(1301u, 2719u));
        const float2 mediumOne = evaluateTerrestrialAdvectedSlopeOctave(
            phase.globalVoxelCell, phase.localVoxelFraction, 2u, safeMetersPerCell, phase.shiftOne, uint2(1301u, 2719u));
        rawSlope += lerp(mediumZero, mediumOne, phase.phaseBlend) * (0.56 * mediumResolveWeight);
    }
    const float2 broadZero = evaluateTerrestrialAdvectedSlopeOctave(
        phase.globalVoxelCell, phase.localVoxelFraction, 4u, safeMetersPerCell, phase.shiftZero * 0.72, uint2(4919u, 6131u));
    const float2 broadOne = evaluateTerrestrialAdvectedSlopeOctave(
        phase.globalVoxelCell, phase.localVoxelFraction, 4u, safeMetersPerCell, phase.shiftOne * 0.72, uint2(4919u, 6131u));
    rawSlope += lerp(broadZero, broadOne, phase.phaseBlend) * (0.44 * broadResolveWeight);

    const float2 crossFlowUnit = float2(-phase.flowUnit.y, phase.flowUnit.x);
    const float2 directionalSlope =
        (phase.flowUnit * (dot(rawSlope, phase.flowUnit) * 0.36) +
         crossFlowUnit * (dot(rawSlope, crossFlowUnit) * 1.44)) * targetRootMeanSquareSlope;
    float3 tangentEastUnit;
    float3 tangentSouthUnit;
    buildSafeChartCurvedTangentBasis(radialUpUnit, tangentEastUnit, tangentSouthUnit);
    float3 perturbedNormal =
        normalize(fluidNormalUnitInOut - (directionalSlope.x * tangentEastUnit + directionalSlope.y * tangentSouthUnit));
    const float normalDotView = dot(perturbedNormal, viewDirectionUnit);
    if (normalDotView < 0.02) {
        perturbedNormal = normalize(perturbedNormal + viewDirectionUnit * (0.02 - normalDotView));
    }
    fluidNormalUnitInOut = perturbedNormal;
}
