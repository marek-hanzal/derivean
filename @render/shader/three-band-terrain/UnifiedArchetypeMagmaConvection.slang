// Per-slab thermal profiles, 555 nm Wien photometric means, and animated open-channel magma convection waves
// shared across Band A, Band B, and Band C unified magma shading. Mirrors CPU InternalMoltenCrustSlabField.hpp.
#pragma once

#include "planet-surface/SurfaceEmissionRadiance.slang"
#include "three-band-terrain/UnifiedArchetypeMagmaLattice.slang"

float3 resolveUnifiedMagmaRiftRimBounce(
    float primaryInsetMeters, float secondaryInsetMeters, float secondaryCrackActivation, float secondaryVisibility,
    float solidMask, float clampedFootprint, float meltGlowScale, float meanRiftKelvin, float localRiftKelvin,
    float cliffRimBand, float3 resolvedNormalUnit, float3 radialUpUnit, float3 wallTangentUnit,
    float3 resolvedAlbedoRgb
) {
    const float rimBounceDistanceFade = 1.0 - smoothstep(1.2, 6.0, clampedFootprint);
    const float activeMask = solidMask * rimBounceDistanceFade * meltGlowScale;
    if (activeMask <= 1.0e-3) {
        return float3(0.0, 0.0, 0.0);
    }
    const float primaryBounceReach = 1.0 - smoothstep(0.0, 7.0, max(primaryInsetMeters, 0.0));
    const float secondaryBounceReach =
        (1.0 - smoothstep(0.0, 2.4, max(secondaryInsetMeters, 0.0))) * secondaryCrackActivation *
        secondaryVisibility * 0.70;
    const float rimBounceProximity = saturate(max(primaryBounceReach, secondaryBounceReach));
    const float bounceSourceKelvin = lerp(meanRiftKelvin, localRiftKelvin, 0.35);
    const float3 riftEmissionRadiance = resolveSurfaceEmissionRadiance(bounceSourceKelvin, float4(0.0, 0.0, 0.0, 0.0));
    const float wallFacing = saturate(0.32 + 0.68 * dot(resolvedNormalUnit, wallTangentUnit));
    const float upwardFacing = saturate(0.30 + 0.70 * dot(resolvedNormalUnit, radialUpUnit));
    const float bounceStrength = lerp(1.65, 2.50, cliffRimBand);
    const float directionalRimBounce = bounceStrength * rimBounceProximity * wallFacing;
    const float overheadVolcanicWrap = 0.24 * upwardFacing * lerp(0.55, 1.0, wallFacing);
    return resolvedAlbedoRgb * riftEmissionRadiance * (activeMask * (directionalRimBounce + overheadVolcanicWrap));
}

struct UnifiedMagmaGapConvectionSample {
    float activeChannelKelvin;
    float3 moltenWaveTiltChart;
    float3 linearAlbedoRgb;
    float roughness;
};

float3 projectWorldVectorToChartSpace(
    float3 worldVector, float3 chartEastWorld, float3 chartUpWorld, float3 chartSouthWorld
) {
    return float3(dot(worldVector, chartEastWorld), dot(worldVector, chartUpWorld), dot(worldVector, chartSouthWorld));
}

float3 resolveMagmaDeltaWorldMeters(
    float2 chartPositionMeters, float4 anchorSurfaceChartAndRadius,
    float3 chartEastWorld, float3 chartUpWorld, float3 chartSouthWorld
) {
    const float planetRadiusMeters = max(anchorSurfaceChartAndRadius.w, 10000.0);
    const float2 scaledChart = chartPositionMeters / planetRadiusMeters;
    const float squaredOffset = dot(scaledChart, scaledChart);
    const float lengthFactor = sqrt(1.0 + squaredOffset);
    const float inverseLengthFactor = 1.0 / lengthFactor;
    const float3 fragmentSurfaceChart = float3(
        chartPositionMeters.x * inverseLengthFactor,
        -planetRadiusMeters * squaredOffset * inverseLengthFactor / (1.0 + lengthFactor),
        chartPositionMeters.y * inverseLengthFactor);
    const float3 deltaSurfaceChart = fragmentSurfaceChart - anchorSurfaceChartAndRadius.xyz;
    return deltaSurfaceChart.x * chartEastWorld + deltaSurfaceChart.y * chartUpWorld +
           deltaSurfaceChart.z * chartSouthWorld;
}

float evaluatePerSlabTopTemperatureKelvin(float slabAgeUnit, float bulkTemperatureKelvin) {
    const float youngSlabKelvin = min(bulkTemperatureKelvin, clamp(bulkTemperatureKelvin * 0.70, 920.0, 1720.0));
    const float midSlabKelvin = min(youngSlabKelvin, clamp(bulkTemperatureKelvin * 0.60, 780.0, 1520.0));
    const float oldSlabKelvin = min(midSlabKelvin, clamp(bulkTemperatureKelvin * 0.50, 620.0, 1340.0));
    const float clampedAgeUnit = saturate(slabAgeUnit);
    return clampedAgeUnit < 0.5 ? lerp(youngSlabKelvin, midSlabKelvin, clampedAgeUnit * 2.0)
                                : lerp(midSlabKelvin, oldSlabKelvin, (clampedAgeUnit - 0.5) * 2.0);
}

float evaluateSlabCenterConductionScale(float insetMeters, float marginConductionReachMeters) {
    return lerp(1.0, 0.94, smoothstep(0.0, marginConductionReachMeters, max(insetMeters, 0.0)));
}

float evaluateSlabTopWithHairlineVeinsKelvin(
    float baseSlabTopKelvin, float localRiftKelvin, float bulkTemperatureKelvin, float slabAgeUnit,
    float secondaryEdgeDistanceMeters, float secondaryVisibility, float fineMicroFade, float meltGlowScale,
    float clampedFootprint, float roughnessNoiseX, float fineMicroNoiseZ
) {
    const float youngPlateFactor = 1.0 - smoothstep(0.0, 0.55, slabAgeUnit);
    const float hairlineWidthMeters = max(0.32, 1.25 * clampedFootprint);
    const float warpedSubEdgeMeters = max(0.0, secondaryEdgeDistanceMeters + fineMicroNoiseZ * 0.14 * fineMicroFade);
    const float hairlineCrackGlow = (1.0 - smoothstep(0.0, hairlineWidthMeters, warpedSubEdgeMeters)) *
                                    youngPlateFactor * secondaryVisibility * meltGlowScale;
    const float creviceGlow = smoothstep(-0.48, -0.82, roughnessNoiseX + 0.32 * fineMicroNoiseZ * fineMicroFade) *
                              youngPlateFactor * fineMicroFade * meltGlowScale * 0.45;
    const float hairlineTargetKelvin =
        clamp(bulkTemperatureKelvin * 0.82, baseSlabTopKelvin, max(baseSlabTopKelvin, localRiftKelvin));
    return lerp(baseSlabTopKelvin, hairlineTargetKelvin, saturate(max(hairlineCrackGlow, creviceGlow)));
}

float evaluateSlabWallAndTopTemperatureKelvin(
    float slabElevationFactor, float slabTopKelvin, float riftKelvin, float bulkTemperatureKelvin
) {
    const float upperRiftKelvin = max(slabTopKelvin, riftKelvin);
    const float rimLowerLipKelvin =
        clamp(clamp(bulkTemperatureKelvin * 0.84, 1250.0, 2080.0), slabTopKelvin, upperRiftKelvin);
    const float rimMidWallKelvin =
        clamp(clamp(bulkTemperatureKelvin * 0.72, 1020.0, 1820.0), slabTopKelvin, rimLowerLipKelvin);
    float resolvedKelvin = lerp(riftKelvin, rimLowerLipKelvin, smoothstep(0.02, 0.28, slabElevationFactor));
    resolvedKelvin = lerp(resolvedKelvin, rimMidWallKelvin, smoothstep(0.24, 0.64, slabElevationFactor));
    return lerp(resolvedKelvin, slabTopKelvin, smoothstep(0.58, 0.88, slabElevationFactor));
}

float evaluateMeanSlabTopWienKelvin(float bulkTemperatureKelvin) {
    const float youngSlabKelvin = evaluatePerSlabTopTemperatureKelvin(0.0, bulkTemperatureKelvin);
    const float midSlabKelvin = evaluatePerSlabTopTemperatureKelvin(0.5, bulkTemperatureKelvin);
    const float oldSlabKelvin = evaluatePerSlabTopTemperatureKelvin(1.0, bulkTemperatureKelvin);
    const float oldAndMidWienKelvin = computeUnifiedMagmaWienMeanKelvin(oldSlabKelvin, midSlabKelvin, 0.5);
    return computeUnifiedMagmaWienMeanKelvin(oldAndMidWienKelvin, youngSlabKelvin, 1.0 / 3.0);
}

float evaluateMeanMoltenChannelWienKelvin(float bulkTemperatureKelvin) {
    const float clotAndBodyWienKelvin =
        computeUnifiedMagmaWienMeanKelvin(bulkTemperatureKelvin * 0.87, bulkTemperatureKelvin * 0.95, 0.78);
    return computeUnifiedMagmaWienMeanKelvin(clotAndBodyWienKelvin, bulkTemperatureKelvin, 0.22);
}

float resolveDynamicSlabAgeUnit(uint2 cellHash, float primaryInsetMeters, float elapsedSeconds) {
    const float baseSlabAgeUnit =
        magmaHashToUnitFloat(advanceMagmaSplitMix64(cellHash ^ uint2(0x27220A95u, 0x517CC1B7u)));
    const float platePhaseUnit =
        magmaHashToUnitFloat(advanceMagmaSplitMix64(cellHash ^ uint2(0xA24BAED4u, 0x963EE407u)));
    const float platePhaseRadians = platePhaseUnit * 6.2831853;
    const float slowCycleOffset = 0.08 * sin(elapsedSeconds * 0.045 + platePhaseRadians);
    const float marginProximity = 1.0 - smoothstep(0.0, 4.0, max(primaryInsetMeters, 0.0));
    const float marginThermalPulse = 0.06 * marginProximity * sin(elapsedSeconds * 0.09 + platePhaseRadians);
    return saturate(baseSlabAgeUnit + slowCycleOffset - marginThermalPulse);
}

UnifiedMagmaGapConvectionSample evaluateUnifiedMagmaGapConvection(
    int3 anchorCellBase, float3 anchorFractionBase, float3 deltaWorldMeters, uint2 planetSeed, float elapsedSeconds,
    float bulkTemperatureKelvin, float3 chartEastWorld, float3 chartUpWorld, float3 chartSouthWorld,
    float3 radialUpUnit
) {
    const float3 primaryAdvectionOffset = elapsedSeconds * float3(0.18, 0.05, -0.14);
    const float3 secondaryAdvectionOffset = -elapsedSeconds * float3(0.11, 0.08, 0.16);
    const float3 primaryConvectionNoise = evaluateUnifiedMagmaVectorNoiseThreeDimensional(
        anchorCellBase, anchorFractionBase, deltaWorldMeters + primaryAdvectionOffset, 3, 1, 3.5,
        planetSeed ^ uint2(0x434F4E31u, 0x4D4F4C54u));
    const float3 secondaryConvectionNoise = evaluateUnifiedMagmaVectorNoiseThreeDimensional(
        anchorCellBase, anchorFractionBase, deltaWorldMeters + secondaryAdvectionOffset, 7, 1, 1.5,
        planetSeed ^ uint2(0x434F4E32u, 0x4D4F4C54u));

    const float veinRidgeDistance = abs(primaryConvectionNoise.z + 0.45 * secondaryConvectionNoise.x);
    const float upwellingVeinWeight =
        (1.0 - smoothstep(0.03, 0.24, veinRidgeDistance)) * smoothstep(-0.30, 0.35, primaryConvectionNoise.y);

    const float moltenBodySignal =
        saturate(0.5 + 0.5 * (0.62 * primaryConvectionNoise.x + 0.38 * secondaryConvectionNoise.y));
    const float moltenBodyRatio = lerp(0.92, 0.97, moltenBodySignal);

    const float skinClotSignal = -0.68 * primaryConvectionNoise.y + 0.32 * secondaryConvectionNoise.z;
    const float skinClotMask = smoothstep(0.24, 0.64, skinClotSignal) * (1.0 - upwellingVeinWeight);
    const float skinClotRatio = lerp(0.90, 0.84, saturate((skinClotSignal - 0.24) / 0.55));

    float channelTemperatureRatio = lerp(moltenBodyRatio, skinClotRatio, skinClotMask);
    channelTemperatureRatio = lerp(channelTemperatureRatio, 1.00, upwellingVeinWeight);

    const float3 waveWorldVector = primaryConvectionNoise * 0.28 + secondaryConvectionNoise * 0.16;
    const float3 waveChartVector =
        projectWorldVectorToChartSpace(waveWorldVector, chartEastWorld, chartUpWorld, chartSouthWorld);
    const float3 waveTangentTilt = waveChartVector - radialUpUnit * dot(waveChartVector, radialUpUnit);

    UnifiedMagmaGapConvectionSample sample;
    sample.activeChannelKelvin = bulkTemperatureKelvin * channelTemperatureRatio;
    sample.moltenWaveTiltChart = waveTangentTilt;
    sample.linearAlbedoRgb = lerp(float3(0.055, 0.042, 0.036), float3(0.062, 0.052, 0.048), skinClotMask);
    sample.roughness = lerp(lerp(0.28, 0.24, skinClotMask), 0.18, upwellingVeinWeight);
    return sample;
}

void accumulateCoarseMagmaScaleContribution(
    int3 anchorCellBase, float3 anchorFractionBase, float3 deltaWorldMeters, int ratioNumerator, int ratioDenominator,
    float cellScaleMeters, uint2 scaleSeed, float wallWidthMeters, float riftHalfWidthMeters, float clampedFootprint,
    float visibilityWeight, float elapsedSeconds, float bulkTemperatureKelvin, float activeMeanChannelKelvin,
    float meltGlowScale, float superheatSurvival, inout float accumulatedTemperatureKelvin,
    inout float accumulatedSolidMask, inout float accumulatedWeight
) {
    const int warpDenominator = max(1, ratioDenominator / 2);
    const float3 coarseNoise = evaluateUnifiedMagmaVectorNoiseThreeDimensional(
        anchorCellBase, anchorFractionBase, deltaWorldMeters, ratioNumerator, warpDenominator,
        cellScaleMeters * 0.5, scaleSeed ^ uint2(0x57415250u, 0x4D4F4C54u));
    const float3 warpedDeltaWorldMeters = deltaWorldMeters + coarseNoise * (0.039 * cellScaleMeters);
    const UnifiedMagmaVoronoiCellHit coarseHit = evaluateUnifiedMagmaVoronoiCell(
        anchorCellBase, anchorFractionBase, warpedDeltaWorldMeters, ratioNumerator, ratioDenominator, cellScaleMeters,
        scaleSeed);
    const float modulatedRiftHalfWidth = riftHalfWidthMeters * (0.78 + 0.44 * (0.5 + 0.5 * coarseNoise.z));
    const float coarseInsetMeters = coarseHit.edgeDistanceMeters - modulatedRiftHalfWidth;
    const float coarseSlabFactor = smoothstep(0.0, max(wallWidthMeters, 1.35 * clampedFootprint), coarseInsetMeters);
    const float coarseSlabAgeUnit =
        resolveDynamicSlabAgeUnit(coarseHit.cellHash, coarseInsetMeters * (28.0 / cellScaleMeters), elapsedSeconds);
    const float coarseCenterConductionScale =
        evaluateSlabCenterConductionScale(coarseInsetMeters, 0.125 * cellScaleMeters);
    const float coarseTopModulation = lerp(0.97, 1.03, 0.5 + 0.5 * coarseNoise.x);
    const float coarseSlabTopKelvin = min(
        bulkTemperatureKelvin,
        evaluatePerSlabTopTemperatureKelvin(coarseSlabAgeUnit, bulkTemperatureKelvin) * coarseCenterConductionScale *
            coarseTopModulation);
    const float activeCoarseRiftKelvin =
        min(bulkTemperatureKelvin, activeMeanChannelKelvin * lerp(0.95, 1.04, 0.5 + 0.5 * coarseNoise.y));
    const float modulatedRiftKelvin = lerp(coarseSlabTopKelvin, activeCoarseRiftKelvin, meltGlowScale);
    const float coarseTemperatureKelvin = lerp(
        modulatedRiftKelvin,
        evaluateSlabWallAndTopTemperatureKelvin(coarseSlabFactor, coarseSlabTopKelvin, modulatedRiftKelvin,
                                                bulkTemperatureKelvin),
        superheatSurvival);
    accumulatedTemperatureKelvin += coarseTemperatureKelvin * visibilityWeight;
    accumulatedSolidMask += saturate(coarseSlabFactor * superheatSurvival) * visibilityWeight;
    accumulatedWeight += visibilityWeight;
}
