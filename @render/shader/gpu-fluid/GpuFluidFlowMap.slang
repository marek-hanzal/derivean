// Cohesive GPU SDF-guided river flowmap owner (273 lines): obstacle deflection (upstream stagnation pillow &
// downstream eddy wake), bend asymmetry (outer cutbank thalweg vs. inner point bar), discharge-weighted confluence
// momentum blending, estuary coupling, and Vlachos (2010) dual-phase flow advection weights.
// References: Vlachos (2010); Chow (1959); Dietrich & Whiting (1989); Best (1987); Horner-Devine et al. (2015)
// (docs/credits.md).
#pragma once

struct VlachosDualPhaseFlowWeights {
    float phaseZero;
    float phaseOne;
    float triangleBlendWeight;
    float timeOffsetZeroSeconds;
    float timeOffsetOneSeconds;
};

// Half-cycle offset Vlachos (2010) dual-phase temporal flow weights with exact 16,380 s integer wrap safety
// (multiple of 1.5 s, 2.0 s, 2.5 s, and 3.0 s periods) eliminating temporal stretching and pulsing.
VlachosDualPhaseFlowWeights evaluateVlachosDualPhaseFlowWeights(float elapsedFlowSeconds,
                                                                float flowCyclePeriodSeconds) {
    const float safePeriodSeconds = max(flowCyclePeriodSeconds, 0.25);
    const float wrappedElapsedSeconds =
        elapsedFlowSeconds - floor(elapsedFlowSeconds * (1.0 / 16380.0)) * 16380.0;
    const float flowCycle = wrappedElapsedSeconds / safePeriodSeconds;
    const float phaseZero = frac(flowCycle);
    const float phaseOne = frac(flowCycle + 0.5);

    VlachosDualPhaseFlowWeights weights;
    weights.phaseZero = phaseZero;
    weights.phaseOne = phaseOne;
    weights.triangleBlendWeight = abs(2.0 * phaseZero - 1.0);
    weights.timeOffsetZeroSeconds = (phaseZero - 0.5) * safePeriodSeconds;
    weights.timeOffsetOneSeconds = (phaseOne - 0.5) * safePeriodSeconds;
    return weights;
}

#ifdef DERIVEAN_GPU_FLUID_FLOWMAP_CLIPMAP
#include "gpu-fluid/GpuFluidEstuaryBackwater.slang"

struct GpuFluidFlowMapSample {
    float2 flowDirectionChartUnit;
    float flowSpeedMetersPerSecond;
    float relaxedFluidElevationMeters;
    float waveExposureScale;
    float3 blendedOpticalAbsorptionRgb;
    float estuaryPlumeTurbidity;
    float obstaclePillowFoam;
    float downstreamWakeCalm;
    float confluenceShearFactor;
    float bendOuterThalwegFactor;
};

// Evaluates world-locked GPU flow vector field, obstacle SDF deflection, bend asymmetry, confluence momentum
// blending, and estuary backwater + sediment plume directly from ColumnContextClipmap.
GpuFluidFlowMapSample evaluateGpuFluidFlowMap(SparseSdfGridUniforms gridUniforms,
                                              ColumnContextClipmapBuffer clipmapBuffer, float2 chartPositionMeters,
                                              FluidClipmapCellSample centerCell, float vertexSpacingMeters) {
    const float centerElevationMeters = centerCell.fluidSurfaceElevationMeters;
    const float centerBedMeters = centerCell.solidBedElevationMeters;
    const float centerDepthMeters = max(centerCell.waterDepthMeters, 0.0);
    const float centerRawSpeed = max(centerCell.fluidOpticsAndVelocity.w, 0.0);
    const float centerTerrestrialFraction = saturate(centerCell.terrestrialFluidFraction);
    const float2 centerRawDirectionUnit =
        normalizeFluidChartVectorOrFallback(centerCell.fluidWaveAndFlow.zw, float2(1.0, 0.0));
    const float nearRadiusMeters = max(vertexSpacingMeters, 0.75);
    const float channelRadiusMeters = max(vertexSpacingMeters * 3.0, 2.75);

    static const float2 compassDirections[8] = {
        float2(1.0, 0.0),         float2(0.70710678, 0.70710678),  float2(0.0, 1.0),
        float2(-0.70710678, 0.70710678), float2(-1.0, 0.0),        float2(-0.70710678, -0.70710678),
        float2(0.0, -1.0),        float2(0.70710678, -0.70710678),
    };

    float2 obstacleClearanceGradient = float2(0.0, 0.0);
    float2 surfaceSlopeGradient = float2(0.0, 0.0);
    float2 bedSlopeGradient = float2(0.0, 0.0);
    float nearestObstacleDistanceMeters = channelRadiusMeters * 1.5;
    float maximumObstacleProtrusionMeters = 0.0;

    const float centerPresence = max(centerCell.fluidChannels.w, 0.02);
    const float centerDischargeWeight =
        centerPresence * max(centerTerrestrialFraction, 0.0) * max(centerDepthMeters, 0.03) * max(centerRawSpeed, 0.12);
    float2 momentumVelocitySum = centerRawDirectionUnit * (centerDischargeWeight * centerRawSpeed);
    float2 directionalResultantSum = centerRawDirectionUnit * centerDischargeWeight;
    float dischargeWeightSum = centerDischargeWeight;
    float speedWeightedSum = centerDischargeWeight * centerRawSpeed;
    float speedSquaredWeightedSum = centerDischargeWeight * centerRawSpeed * centerRawSpeed;
    float2 upstreamDirectionSum = float2(0.0, 0.0);
    float2 downstreamDirectionSum = float2(0.0, 0.0);
    float channelDepthSum = centerPresence * centerDepthMeters;
    float channelDepthWeightSum = centerPresence;
    FluidEstuaryAccumulator estuary =
        makeInitialFluidEstuaryAccumulator(centerCell, centerRawDirectionUnit, centerPresence);

    [unroll]
    for (int tapIndex = 0; tapIndex < 12; ++tapIndex) {
        const bool isOuterTap = (tapIndex >= 8);
        const float2 offsetUnit = compassDirections[isOuterTap ? ((tapIndex - 8) * 2) : tapIndex];
        const float tapRadiusMeters =
            isOuterTap ? channelRadiusMeters : (((tapIndex & 1) != 0) ? (nearRadiusMeters * 1.35) : nearRadiusMeters);
        const FluidClipmapCellSample neighbor =
            sampleFluidClipmapCell(gridUniforms, clipmapBuffer, chartPositionMeters + offsetUnit * tapRadiusMeters);
        accumulateFluidEstuaryNeighbor(neighbor, offsetUnit, centerRawDirectionUnit, estuary);
        if (centerTerrestrialFraction <= 1.0e-3) {
            continue;
        }
        const float tapClearanceMeters = centerElevationMeters - neighbor.solidBedElevationMeters;
        if (!isOuterTap) {
            obstacleClearanceGradient += offsetUnit * (clamp(tapClearanceMeters, -2.2, 2.2) / tapRadiusMeters);
            if (tapClearanceMeters <= 0.05) {
                nearestObstacleDistanceMeters = min(nearestObstacleDistanceMeters, tapRadiusMeters);
                maximumObstacleProtrusionMeters = max(maximumObstacleProtrusionMeters, -tapClearanceMeters);
            }
        } else if (tapClearanceMeters <= 0.05) {
            nearestObstacleDistanceMeters = min(nearestObstacleDistanceMeters, tapRadiusMeters);
        }

        const float tapPresence = neighbor.fluidChannels.w;
        const bool tapHasFluid =
            tapPresence > 0.015 || ((neighbor.columnFlags & sparseSdfColumnFlagHasActiveFluidSurface) != 0u);
        const bool tapIsMolten = tapHasFluid && ((neighbor.columnFlags & sparseSdfColumnFlagMoltenPlate) != 0u);
        if (!tapHasFluid || tapIsMolten) {
            continue;
        }
        const float safeTapPresence = max(tapPresence, 0.02);
        const float tapDepth = max(neighbor.waterDepthMeters, 0.0);
        const float tapTerrestrialFraction = saturate(neighbor.terrestrialFluidFraction);
        const float sameRegimeWeight = 1.0 - abs(tapTerrestrialFraction - centerTerrestrialFraction);
        if (sameRegimeWeight > 1.0e-3) {
            const float inverseRadius = sameRegimeWeight / tapRadiusMeters;
            surfaceSlopeGradient +=
                offsetUnit * (clamp(neighbor.fluidSurfaceElevationMeters - centerElevationMeters, -2.0, 2.0) * inverseRadius);
            bedSlopeGradient +=
                offsetUnit * (clamp(neighbor.solidBedElevationMeters - centerBedMeters, -2.0, 2.0) * inverseRadius);
            const float samePresence = safeTapPresence * sameRegimeWeight;
            channelDepthSum += samePresence * tapDepth;
            channelDepthWeightSum += samePresence;
        }
        if (tapTerrestrialFraction > 1.0e-3) {
            const float tapSpeed = max(neighbor.fluidOpticsAndVelocity.w, 0.0);
            const float2 tapDirectionUnit =
                normalizeFluidChartVectorOrFallback(neighbor.fluidWaveAndFlow.zw, centerRawDirectionUnit);
            const float tapDischarge =
                safeTapPresence * tapTerrestrialFraction * max(tapDepth, 0.03) * max(tapSpeed, 0.12);
            momentumVelocitySum += tapDirectionUnit * (tapDischarge * tapSpeed);
            directionalResultantSum += tapDirectionUnit * tapDischarge;
            dischargeWeightSum += tapDischarge;
            speedWeightedSum += tapDischarge * tapSpeed;
            speedSquaredWeightedSum += tapDischarge * tapSpeed * tapSpeed;
            const float alongReference = dot(offsetUnit, centerRawDirectionUnit);
            upstreamDirectionSum += tapDirectionUnit * (max(-alongReference, 0.0) * tapDischarge);
            downstreamDirectionSum += tapDirectionUnit * (max(alongReference, 0.0) * tapDischarge);
        }
    }

    // Accumulate 4.5 m + 9.0 m estuary shells BEFORE nearEstuaryBoundary so backwater and plumes never clip at 2.75 m.
    accumulateFarEstuaryProbes(gridUniforms, clipmapBuffer, chartPositionMeters, vertexSpacingMeters,
                               centerRawDirectionUnit, estuary);
    const bool nearEstuaryBoundary = (centerTerrestrialFraction > 1.0e-3 && estuary.openBasinWeight > 1.0e-3) ||
                                     (centerTerrestrialFraction < 0.999 && estuary.riverPresenceSum > 1.0e-3);
    if (centerTerrestrialFraction <= 1.0e-3 && !nearEstuaryBoundary) {
        GpuFluidFlowMapSample openOceanResult;
        openOceanResult.flowDirectionChartUnit = centerRawDirectionUnit;
        openOceanResult.flowSpeedMetersPerSecond = centerRawSpeed;
        openOceanResult.relaxedFluidElevationMeters = centerElevationMeters;
        openOceanResult.waveExposureScale = 1.0;
        openOceanResult.blendedOpticalAbsorptionRgb = centerCell.fluidOpticsAndVelocity.xyz;
        openOceanResult.estuaryPlumeTurbidity = 0.0;
        openOceanResult.obstaclePillowFoam = 0.0;
        openOceanResult.downstreamWakeCalm = 0.0;
        openOceanResult.confluenceShearFactor = 0.0;
        openOceanResult.bendOuterThalwegFactor = 0.5;
        return openOceanResult;
    }

    float2 resolvedFlowUnit = centerRawDirectionUnit;
    float resolvedSpeed = centerRawSpeed;
    float obstaclePillowFoam = 0.0;
    float downstreamWakeCalm = 0.0;
    float confluenceShearFactor = 0.0;
    float bendOuterThalwegFactor = 0.50;
    if (centerTerrestrialFraction > 1.0e-3) {
        // Discharge-weighted confluence momentum blending + downhill tangent + mixing shear detection (Best 1987).
        const float safeDischargeSum = max(dischargeWeightSum, 1.0e-5);
        const float meanFlowSpeed = speedWeightedSum / safeDischargeSum;
        const float2 downhillTangent = -(surfaceSlopeGradient * 0.65 + bedSlopeGradient * 0.25);
        const float2 rawFlowUnit = normalizeFluidChartVectorOrFallback(
            (momentumVelocitySum / safeDischargeSum) +
                downhillTangent * lerp(0.55, 0.18, smoothstep(0.15, 1.20, meanFlowSpeed)),
            centerRawDirectionUnit);
        const float directionalSpread = 1.0 - saturate(length(directionalResultantSum) / safeDischargeSum);
        const float speedVarianceRatio =
            max((speedSquaredWeightedSum / safeDischargeSum) - meanFlowSpeed * meanFlowSpeed, 0.0) /
            max(meanFlowSpeed * meanFlowSpeed, 0.16);
        confluenceShearFactor =
            saturate(smoothstep(0.05, 0.32, directionalSpread) * 0.85 +
                     smoothstep(0.08, 0.55, speedVarianceRatio) * smoothstep(0.015, 0.16, directionalSpread) * 0.45) *
            smoothstep(0.20, 0.85, meanFlowSpeed) * centerTerrestrialFraction;

        // Obstacle & bank SDF repulsion keeping streamlines strictly tangential around bends, boulders, and ledges.
        const float sdfGradientLength = length(obstacleClearanceGradient);
        const float2 obstacleNormalUnit =
            sdfGradientLength > 1.0e-4 ? (obstacleClearanceGradient / sdfGradientLength)
                                       : float2(-rawFlowUnit.y, rawFlowUnit.x);
        const float obstacleDistanceMeters = min(
            max(centerElevationMeters - centerBedMeters, 0.0) / max(sdfGradientLength, 0.28),
            nearestObstacleDistanceMeters);
        const float bandABoost = 0.70 + 0.30 * computeBandACarvingEnvelope(
            gridUniforms, float3(chartPositionMeters.x, centerElevationMeters, chartPositionMeters.y));
        const float obstacleProximity = (1.0 - smoothstep(0.15, 1.85, obstacleDistanceMeters)) *
                                        smoothstep(0.02, 0.16, sdfGradientLength) * bandABoost;
        const float inwardImpact = dot(rawFlowUnit, -obstacleNormalUnit);
        const float2 fallbackPerpendicular = float2(-obstacleNormalUnit.y, obstacleNormalUnit.x);
        const float2 obstacleTangentUnit = normalizeFluidChartVectorOrFallback(
            rawFlowUnit - obstacleNormalUnit * dot(rawFlowUnit, obstacleNormalUnit),
            fallbackPerpendicular * (dot(fallbackPerpendicular, rawFlowUnit) >= 0.0 ? 1.0 : -1.0));
        const float deflectWeight =
            saturate(obstacleProximity * max(smoothstep(-0.08, 0.58, inwardImpact), 0.55 * (1.0 - abs(inwardImpact))));
        const float2 terrestrialFlowUnit =
            normalizeFluidChartVectorOrFallback(lerp(rawFlowUnit, obstacleTangentUnit, deflectWeight), rawFlowUnit);
        resolvedFlowUnit = normalizeFluidChartVectorOrFallback(
            lerp(centerRawDirectionUnit, terrestrialFlowUnit, centerTerrestrialFraction), centerRawDirectionUnit);

        const float obstacleWaveGate =
            smoothstep(0.22, 1.15, meanFlowSpeed) *
            (0.42 + 0.58 * smoothstep(-0.04, 0.32, maximumObstacleProtrusionMeters));
        obstaclePillowFoam =
            saturate(obstacleProximity * smoothstep(0.12, 0.76, inwardImpact) * obstacleWaveGate) *
            centerTerrestrialFraction;
        downstreamWakeCalm =
            saturate(obstacleProximity * smoothstep(0.14, 0.78, -inwardImpact) * obstacleWaveGate) *
            centerTerrestrialFraction;

        // Bend asymmetry (outer cutbank thalweg vs. inner point bar; Dietrich & Whiting 1989).
        const float meanChannelDepth = channelDepthSum / max(channelDepthWeightSum, 1.0e-4);
        const float depthAsymmetry = clamp((centerDepthMeters - meanChannelDepth) / max(meanChannelDepth, 0.22), -1.0, 1.0);
        const float2 innerBendTurnVector = normalizeFluidChartVectorOrFallback(downstreamDirectionSum, rawFlowUnit) -
                                           normalizeFluidChartVectorOrFallback(upstreamDirectionSum, rawFlowUnit);
        const float rawBendOuterThalwegFactor = saturate(
            0.50 + 0.32 * depthAsymmetry + 0.26 * clamp(dot(obstacleNormalUnit, innerBendTurnVector) * 1.45, -1.0, 1.0));
        bendOuterThalwegFactor = lerp(0.50, rawBendOuterThalwegFactor, centerTerrestrialFraction);
        const float obstacleSpeedFactor = (1.0 - 0.32 * obstaclePillowFoam) * (1.0 - 0.52 * downstreamWakeCalm) *
                                          (1.0 + 0.20 * obstacleProximity * (1.0 - abs(inwardImpact)));
        const float terrestrialSpeed =
            max(max(centerRawSpeed, meanFlowSpeed * 0.85) * lerp(0.72, 1.24, bendOuterThalwegFactor) * obstacleSpeedFactor,
                0.0);
        resolvedSpeed = lerp(centerRawSpeed, terrestrialSpeed, centerTerrestrialFraction);
    }

    GpuFluidFlowMapSample result;
    result.flowDirectionChartUnit = resolvedFlowUnit;
    result.flowSpeedMetersPerSecond = resolvedSpeed;
    result.relaxedFluidElevationMeters = centerElevationMeters;
    result.waveExposureScale = 1.0;
    result.blendedOpticalAbsorptionRgb = centerCell.fluidOpticsAndVelocity.xyz;
    result.estuaryPlumeTurbidity = 0.0;
    if (nearEstuaryBoundary) {
        const FluidEstuaryTransitionResult estuaryResult = resolveEstuaryBackwaterAndPlume(
            centerElevationMeters, centerBedMeters, centerCell.fluidOpticsAndVelocity.xyz, centerRawDirectionUnit,
            resolvedFlowUnit, resolvedSpeed, centerTerrestrialFraction, estuary);
        result.relaxedFluidElevationMeters = estuaryResult.relaxedFluidElevationMeters;
        result.flowSpeedMetersPerSecond = estuaryResult.resolvedFlowSpeedMetersPerSecond;
        result.flowDirectionChartUnit = estuaryResult.resolvedFlowDirectionChartUnit;
        result.waveExposureScale = estuaryResult.waveExposureScale;
        result.blendedOpticalAbsorptionRgb = estuaryResult.blendedOpticalAbsorptionRgb;
        result.estuaryPlumeTurbidity = estuaryResult.estuaryPlumeTurbidity;
    }
    result.obstaclePillowFoam = obstaclePillowFoam;
    result.downstreamWakeCalm = downstreamWakeCalm;
    result.confluenceShearFactor = confluenceShearFactor;
    result.bendOuterThalwegFactor = bendOuterThalwegFactor;
    return result;
}
#endif
