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
                                                           float2 centerRawDirectionUnit, float centerPresence) {
    const float centerRawSpeed = max(centerCell.fluidOpticsAndVelocity.w, 0.0);
    const float centerTerrestrialFraction = saturate(centerCell.terrestrialFluidFraction);
    const float riverWeight = centerPresence * centerTerrestrialFraction;
    const float basinWeight = centerPresence * (1.0 - centerTerrestrialFraction);
    FluidEstuaryAccumulator estuary;
    estuary.openBasinWeight = basinWeight;
    estuary.openBasinElevationSum = centerCell.fluidSurfaceElevationMeters * basinWeight;
    estuary.riverPresenceSum = riverWeight;
    estuary.riverSpeedWeightedSum = centerRawSpeed * riverWeight;
    estuary.riverOutflowVelocitySum = centerRawDirectionUnit * (centerRawSpeed * riverWeight);
    estuary.riverAbsorptionSum = centerCell.fluidOpticsAndVelocity.xyz * riverWeight;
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
    const float tapTerrestrialFraction = saturate(neighbor.terrestrialFluidFraction);
    const float riverWeight = safePresence * tapTerrestrialFraction;
    const float basinWeight = safePresence * (1.0 - tapTerrestrialFraction);
    accumulatorInOut.totalFluidWeight += safePresence;
    if (riverWeight > 1.0e-5) {
        const float tapSpeed = max(neighbor.fluidOpticsAndVelocity.w, 0.0);
        const float2 tapDirectionUnit =
            normalizeFluidChartVectorOrFallback(neighbor.fluidWaveAndFlow.zw, fallbackDirectionUnit);
        accumulatorInOut.riverPresenceSum += riverWeight;
        accumulatorInOut.riverSpeedWeightedSum += tapSpeed * riverWeight;
        accumulatorInOut.riverOutflowVelocitySum += tapDirectionUnit * (tapSpeed * riverWeight);
        accumulatorInOut.riverAbsorptionSum += neighbor.fluidOpticsAndVelocity.xyz * riverWeight;
        accumulatorInOut.riverCentroidOffsetSum += offsetUnit * (riverWeight * max(tapSpeed, 0.10));
    }
    if (basinWeight > 1.0e-5) {
        accumulatorInOut.openBasinWeight += basinWeight;
        accumulatorInOut.openBasinElevationSum += neighbor.fluidSurfaceElevationMeters * basinWeight;
    }
}

void accumulateFarEstuaryProbes(SparseSdfGridUniforms gridUniforms, ColumnContextClipmapBuffer clipmapBuffer,
                                float2 chartPositionMeters, float vertexSpacingMeters, float2 centerRawDirectionUnit,
                                inout FluidEstuaryAccumulator estuaryInOut) {
    static const float2 cardinalOffsets[4] = {
        float2(1.0, 0.0), float2(0.0, 1.0), float2(-1.0, 0.0), float2(0.0, -1.0),
    };
    static const float2 diagonalOffsets[4] = {
        float2(0.70710678, 0.70710678), float2(-0.70710678, 0.70710678),
        float2(-0.70710678, -0.70710678), float2(0.70710678, -0.70710678),
    };
    const float estuaryProbeRadiusMeters = max(vertexSpacingMeters * 7.0, 9.0);
    const float midProbeRadiusMeters = 0.5 * estuaryProbeRadiusMeters;
    [unroll]
    for (int probeIndex = 0; probeIndex < 4; ++probeIndex) {
        const float2 midOffsetUnit = diagonalOffsets[probeIndex];
        const FluidClipmapCellSample midNeighbor = sampleFluidClipmapCell(
            gridUniforms, clipmapBuffer, chartPositionMeters + midOffsetUnit * midProbeRadiusMeters);
        accumulateFluidEstuaryNeighbor(midNeighbor, midOffsetUnit, centerRawDirectionUnit, estuaryInOut);

        const float2 farOffsetUnit = cardinalOffsets[probeIndex];
        const FluidClipmapCellSample farNeighbor = sampleFluidClipmapCell(
            gridUniforms, clipmapBuffer, chartPositionMeters + farOffsetUnit * estuaryProbeRadiusMeters);
        accumulateFluidEstuaryNeighbor(farNeighbor, farOffsetUnit, centerRawDirectionUnit, estuaryInOut);
    }
}

FluidEstuaryTransitionResult resolveEstuaryBackwaterAndPlume(
    float centerElevationMeters, float centerBedMeters, float3 centerAbsorptionRgb, float2 centerRawDirectionUnit,
    float2 resolvedFlowUnit, float resolvedSpeed, float centerTerrestrialFraction, FluidEstuaryAccumulator estuary
) {
    const float clampedTerrestrialFraction = saturate(centerTerrestrialFraction);
    const float openBasinFraction = saturate(estuary.openBasinWeight / max(estuary.totalFluidWeight, 1.0e-4));
    const float riverFraction = saturate(estuary.riverPresenceSum / max(estuary.totalFluidWeight, 1.0e-4));
    const float safeRiverPresence = max(estuary.riverPresenceSum, 1.0e-4);
    const float meanMouthSpeed = estuary.riverSpeedWeightedSum / safeRiverPresence;
    const float2 riverOutflowUnit =
        normalizeFluidChartVectorOrFallback(estuary.riverOutflowVelocitySum, resolvedFlowUnit);

    const bool hasOpenBasinSupport = estuary.openBasinWeight > 1.0e-4;
    const float receivingElevationMeters =
        hasOpenBasinSupport ? (estuary.openBasinElevationSum / estuary.openBasinWeight) : centerElevationMeters;
    const float backwaterHeadGate =
        1.0 - smoothstep(3.5, 6.0, abs(centerElevationMeters - receivingElevationMeters));
    const float backwaterWeight =
        hasOpenBasinSupport
            ? (max(smoothstep(0.03, 0.28, openBasinFraction), 1.0 - clampedTerrestrialFraction) * backwaterHeadGate)
            : 0.0;
    const float elevationRelaxWeight = backwaterWeight * smoothstep(0.0, 0.01, clampedTerrestrialFraction);

    const float openBasinWaveExposureScale = 1.0 - 0.68 * smoothstep(0.12, 0.82, riverFraction);
    const float terrestrialWaveExposureScale = saturate(backwaterWeight) * openBasinWaveExposureScale;
    const float terrestrialSpeed = resolvedSpeed * (1.0 - 0.62 * backwaterWeight);
    const float terrestrialPlumeTurbidity =
        saturate(smoothstep(0.12, 0.90, meanMouthSpeed) * backwaterWeight * 0.80);

    const bool hasRiverSupport = estuary.riverPresenceSum > 1.0e-4;
    const float2 awayFromRiverUnit =
        normalizeFluidChartVectorOrFallback(-estuary.riverCentroidOffsetSum, riverOutflowUnit);
    const float jetElongation = smoothstep(-0.30, 0.85, dot(awayFromRiverUnit, riverOutflowUnit));
    const float openBasinPlumeTurbidity =
        hasRiverSupport ? saturate(smoothstep(0.02, 0.68, riverFraction) * smoothstep(0.12, 1.25, meanMouthSpeed) *
                                   (0.35 + 0.65 * jetElongation))
                        : 0.0;
    const float3 openBasinAbsorptionRgb =
        hasRiverSupport
            ? lerp(centerAbsorptionRgb, estuary.riverAbsorptionSum / safeRiverPresence, openBasinPlumeTurbidity * 0.72)
            : centerAbsorptionRgb;
    const float openBasinSpeed =
        hasRiverSupport ? max(resolvedSpeed, meanMouthSpeed * openBasinPlumeTurbidity * 0.55) : resolvedSpeed;
    const float2 openBasinDirectionUnit =
        hasRiverSupport
            ? normalizeFluidChartVectorOrFallback(
                  lerp(centerRawDirectionUnit, riverOutflowUnit, openBasinPlumeTurbidity * 0.85),
                  centerRawDirectionUnit)
            : centerRawDirectionUnit;

    FluidEstuaryTransitionResult transition;
    transition.relaxedFluidElevationMeters =
        lerp(centerElevationMeters, max(receivingElevationMeters, centerBedMeters + 0.02), elevationRelaxWeight);
    transition.resolvedFlowSpeedMetersPerSecond = lerp(openBasinSpeed, terrestrialSpeed, clampedTerrestrialFraction);
    transition.resolvedFlowDirectionChartUnit = normalizeFluidChartVectorOrFallback(
        lerp(openBasinDirectionUnit, resolvedFlowUnit, clampedTerrestrialFraction), resolvedFlowUnit);
    transition.waveExposureScale =
        lerp(openBasinWaveExposureScale, terrestrialWaveExposureScale, clampedTerrestrialFraction);
    transition.blendedOpticalAbsorptionRgb =
        lerp(openBasinAbsorptionRgb, centerAbsorptionRgb, clampedTerrestrialFraction);
    transition.estuaryPlumeTurbidity =
        lerp(openBasinPlumeTurbidity, terrestrialPlumeTurbidity, clampedTerrestrialFraction);
    return transition;
}

// Resolves dry shoreline bank vertex elevation & presence: keeps rising uphill banks strictly level at targetElevation
// (so the water plane intersects smooth curved banks cleanly at depth == 0), while keeping dry cliff/rimstone drops
// tucked cleanly beneath solidBed - 0.05 m with unchanged presence so elevated cascade lips never drape dry cliffs.
void resolveDryShorelineBankVertex(float bedElevationMeters, float currentFluidElevationMeters,
                                   float currentPresence, float wetElevationSum, float wetWeightSum,
                                   float neighborTerrestrialFraction, out float resolvedElevationOut,
                                   out float resolvedPresenceOut) {
    resolvedPresenceOut = currentPresence;
    if (wetWeightSum <= 0.0) {
        resolvedElevationOut = min(currentFluidElevationMeters, bedElevationMeters - 0.05);
        return;
    }
    const float targetElevationMeters = wetElevationSum / wetWeightSum;
    const float bedMinusTargetMeters = bedElevationMeters - targetElevationMeters;
    const float cliffDropTuck =
        (1.0 - smoothstep(-0.08, 0.02, bedMinusTargetMeters)) * saturate(neighborTerrestrialFraction);
    resolvedElevationOut =
        lerp(targetElevationMeters, min(targetElevationMeters, bedElevationMeters - 0.05), cliffDropTuck);
}
