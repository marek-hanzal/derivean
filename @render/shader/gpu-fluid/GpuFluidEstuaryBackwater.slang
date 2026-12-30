// Seamless estuary M1/M2 backwater curve relaxation, unified wave-regime handoff, soft elongated sediment river
// plume evaluation, and smooth terrestrial bank shoreline pull helpers for GPU fluid meshlet synthesis.
// References: Chow (1959); Henderson (1966); Horner-Devine et al. (2015) (docs/credits.md).
#pragma once

#include "gpu-fluid/GpuFluidClipmapSampling.slang"

struct FluidEstuaryAccumulator {
    float openBasinWeight;
    float openBasinElevationSum;
    float riverPresenceSum;
    float riverSpeedWeightedSum;
    float2 riverOutflowVelocitySum;
    float3 riverAbsorptionSum;
    float2 riverCentroidOffsetSum;
    float totalFluidWeight;
};

struct FluidEstuaryTransitionResult {
    float relaxedFluidElevationMeters;
    float resolvedFlowSpeedMetersPerSecond;
    float2 resolvedFlowDirectionChartUnit;
    float waveExposureScale;
    float3 blendedOpticalAbsorptionRgb;
    float estuaryPlumeTurbidity;
};

float2 normalizeFluidChartVectorOrFallback(float2 rawVector, float2 fallbackUnit) {
    const float vectorLength = length(rawVector);
    return vectorLength > 1.0e-4 ? (rawVector / vectorLength) : fallbackUnit;
}

FluidEstuaryAccumulator makeInitialFluidEstuaryAccumulator(FluidClipmapCellSample centerCell,
                                                           float2 centerRawDirectionUnit, float centerPresence,
                                                           bool centerIsTerrestrialFluid) {
    const float centerRawSpeed = max(centerCell.fluidOpticsAndVelocity.w, 0.0);
    FluidEstuaryAccumulator estuary;
    estuary.openBasinWeight = centerIsTerrestrialFluid ? 0.0 : centerPresence;
    estuary.openBasinElevationSum = centerIsTerrestrialFluid ? 0.0 : (centerCell.fluidSurfaceElevationMeters * centerPresence);
    estuary.riverPresenceSum = centerIsTerrestrialFluid ? centerPresence : 0.0;
    estuary.riverSpeedWeightedSum = centerIsTerrestrialFluid ? (centerRawSpeed * centerPresence) : 0.0;
    estuary.riverOutflowVelocitySum =
        centerIsTerrestrialFluid ? (centerRawDirectionUnit * centerRawSpeed * centerPresence) : float2(0.0, 0.0);
    estuary.riverAbsorptionSum =
        centerIsTerrestrialFluid ? (centerCell.fluidOpticsAndVelocity.xyz * centerPresence) : float3(0.0, 0.0, 0.0);
    estuary.riverCentroidOffsetSum = float2(0.0, 0.0);
    estuary.totalFluidWeight = centerPresence;
    return estuary;
}

void accumulateFluidEstuaryNeighbor(FluidClipmapCellSample neighbor, float2 offsetUnit, float2 fallbackDirectionUnit,
                                    inout FluidEstuaryAccumulator accumulatorInOut) {
    const float tapPresence = neighbor.fluidChannels.w;
    const bool tapHasFluid =
        tapPresence > 0.015 || ((neighbor.columnFlags & sparseSdfColumnFlagHasActiveFluidSurface) != 0u);
    const float tapIntrinsicMelt = tapPresence > 1.0e-3 ? saturate(neighbor.fluidChannels.x / tapPresence) : 0.0;
    const bool tapIsMolten =
        tapHasFluid && (tapIntrinsicMelt > 0.05 || ((neighbor.columnFlags & sparseSdfColumnFlagMoltenPlate) != 0u));
    if (!tapHasFluid || tapIsMolten) {
        return;
    }
    const float safePresence = max(tapPresence, 0.02);
    accumulatorInOut.totalFluidWeight += safePresence;
    if ((neighbor.columnFlags & sparseSdfColumnFlagIsTerrestrialFluid) != 0u) {
        const float tapSpeed = max(neighbor.fluidOpticsAndVelocity.w, 0.0);
        const float2 tapDirectionUnit =
            normalizeFluidChartVectorOrFallback(neighbor.fluidWaveAndFlow.zw, fallbackDirectionUnit);
        accumulatorInOut.riverPresenceSum += safePresence;
        accumulatorInOut.riverSpeedWeightedSum += tapSpeed * safePresence;
        accumulatorInOut.riverOutflowVelocitySum += tapDirectionUnit * (tapSpeed * safePresence);
        accumulatorInOut.riverAbsorptionSum += neighbor.fluidOpticsAndVelocity.xyz * safePresence;
        accumulatorInOut.riverCentroidOffsetSum += offsetUnit * (safePresence * max(tapSpeed, 0.10));
    } else {
        accumulatorInOut.openBasinWeight += safePresence;
        accumulatorInOut.openBasinElevationSum += neighbor.fluidSurfaceElevationMeters * safePresence;
    }
}

FluidEstuaryTransitionResult resolveEstuaryBackwaterAndPlume(
    SparseSdfGridUniforms gridUniforms, ColumnContextClipmapBuffer clipmapBuffer, float2 chartPositionMeters,
    float vertexSpacingMeters, float centerElevationMeters, float centerBedMeters, float3 centerAbsorptionRgb,
    float2 centerRawDirectionUnit, float2 resolvedFlowUnit, float resolvedSpeed, bool centerIsTerrestrialFluid,
    inout FluidEstuaryAccumulator estuaryInOut
) {
    static const float2 cardinalOffsets[4] = {
        float2(1.0, 0.0), float2(0.0, 1.0), float2(-1.0, 0.0), float2(0.0, -1.0),
    };
    const float estuaryProbeRadiusMeters = max(vertexSpacingMeters * 7.0, 9.0);
    [unroll]
    for (int cardinalIndex = 0; cardinalIndex < 4; ++cardinalIndex) {
        const float2 offsetUnit = cardinalOffsets[cardinalIndex];
        const FluidClipmapCellSample farNeighbor = sampleFluidClipmapCell(
            gridUniforms, clipmapBuffer, chartPositionMeters + offsetUnit * estuaryProbeRadiusMeters);
        accumulateFluidEstuaryNeighbor(farNeighbor, offsetUnit, centerRawDirectionUnit, estuaryInOut);
    }

    FluidEstuaryTransitionResult transition;
    transition.relaxedFluidElevationMeters = centerElevationMeters;
    transition.resolvedFlowSpeedMetersPerSecond = resolvedSpeed;
    transition.resolvedFlowDirectionChartUnit = resolvedFlowUnit;
    transition.waveExposureScale = 1.0;
    transition.blendedOpticalAbsorptionRgb = centerAbsorptionRgb;
    transition.estuaryPlumeTurbidity = 0.0;

    const float openBasinFraction = saturate(estuaryInOut.openBasinWeight / max(estuaryInOut.totalFluidWeight, 1.0e-4));
    const float riverFraction = saturate(estuaryInOut.riverPresenceSum / max(estuaryInOut.totalFluidWeight, 1.0e-4));
    const float safeRiverPresence = max(estuaryInOut.riverPresenceSum, 1.0e-4);
    const float meanMouthSpeed = estuaryInOut.riverSpeedWeightedSum / safeRiverPresence;
    const float2 riverOutflowUnit =
        normalizeFluidChartVectorOrFallback(estuaryInOut.riverOutflowVelocitySum, resolvedFlowUnit);

    if (centerIsTerrestrialFluid && estuaryInOut.openBasinWeight > 1.0e-3) {
        const float receivingElevationMeters = estuaryInOut.openBasinElevationSum / estuaryInOut.openBasinWeight;
        const float backwaterWeight =
            smoothstep(0.05, 0.72, openBasinFraction) *
            (1.0 - smoothstep(3.5, 6.0, abs(centerElevationMeters - receivingElevationMeters)));
        transition.relaxedFluidElevationMeters =
            lerp(centerElevationMeters, max(receivingElevationMeters, centerBedMeters + 0.02), backwaterWeight);
        transition.resolvedFlowSpeedMetersPerSecond = resolvedSpeed * (1.0 - 0.62 * backwaterWeight);
        transition.estuaryPlumeTurbidity = saturate(smoothstep(0.12, 0.90, meanMouthSpeed) * backwaterWeight * 0.80);
        transition.waveExposureScale = saturate(backwaterWeight);
    } else if (!centerIsTerrestrialFluid && estuaryInOut.riverPresenceSum > 1.0e-3) {
        const float2 awayFromRiverUnit =
            normalizeFluidChartVectorOrFallback(-estuaryInOut.riverCentroidOffsetSum, riverOutflowUnit);
        const float jetElongation = smoothstep(-0.30, 0.85, dot(awayFromRiverUnit, riverOutflowUnit));
        const float plumeTurbidity = saturate(smoothstep(0.02, 0.68, riverFraction) *
                                              smoothstep(0.12, 1.25, meanMouthSpeed) * (0.35 + 0.65 * jetElongation));
        transition.estuaryPlumeTurbidity = plumeTurbidity;
        transition.blendedOpticalAbsorptionRgb =
            lerp(centerAbsorptionRgb, estuaryInOut.riverAbsorptionSum / safeRiverPresence, plumeTurbidity * 0.72);
        transition.resolvedFlowSpeedMetersPerSecond = max(resolvedSpeed, meanMouthSpeed * plumeTurbidity * 0.55);
        transition.resolvedFlowDirectionChartUnit = normalizeFluidChartVectorOrFallback(
            lerp(centerRawDirectionUnit, riverOutflowUnit, plumeTurbidity * 0.85), centerRawDirectionUnit);
        transition.waveExposureScale = 1.0 - 0.68 * smoothstep(0.12, 0.82, riverFraction);
    }
    return transition;
}

// Resolves dry shoreline bank vertex elevation & presence: keeps rising uphill banks strictly level at targetElevation
// (so the water plane intersects smooth curved banks cleanly at depth == 0), while keeping dry cliff/rimstone drops
// tucked cleanly beneath solidBed - 0.05 m with unchanged presence so elevated cascade lips never drape dry cliffs.
void resolveDryShorelineBankVertex(float bedElevationMeters, float currentFluidElevationMeters,
                                   float currentPresence, float wetElevationSum, float wetWeightSum,
                                   bool neighborIsTerrestrial, out float resolvedElevationOut,
                                   out float resolvedPresenceOut) {
    resolvedPresenceOut = currentPresence;
    if (wetWeightSum <= 0.0) {
        resolvedElevationOut = min(currentFluidElevationMeters, bedElevationMeters - 0.05);
        return;
    }
    const float targetElevationMeters = wetElevationSum / wetWeightSum;
    if (!neighborIsTerrestrial) {
        resolvedElevationOut = targetElevationMeters;
        return;
    }
    const float bedMinusTargetMeters = bedElevationMeters - targetElevationMeters;
    const float cliffDropTuck = 1.0 - smoothstep(-0.08, 0.02, bedMinusTargetMeters);
    resolvedElevationOut =
        lerp(targetElevationMeters, min(targetElevationMeters, bedElevationMeters - 0.05), cliffDropTuck);
}
