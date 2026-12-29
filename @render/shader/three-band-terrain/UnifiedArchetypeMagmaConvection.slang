// Per-slab thermal profiles, 555 nm Wien photometric means, and animated open-channel magma convection waves
// shared across Band A, Band B, and Band C unified magma shading. Mirrors CPU InternalMoltenCrustSlabField.hpp.
#pragma once

#include "planet-surface/SurfaceEmissionRadiance.slang"
#include "three-band-terrain/UnifiedArchetypeMagmaLattice.slang"

float3 resolveUnifiedMagmaRiftRimBounce(
    float primaryInsetMeters, float secondaryInsetMeters, float secondaryCrackActivation, float secondaryVisibility,
    float solidMask, float clampedFootprint, float meltGlowScale, float meanRiftKelvin, float localRiftKelvin,
    float cliffRimBand, float3 resolvedNormalUnit, float3 wallTangentUnit, float3 resolvedAlbedoRgb
) {
    const float rimBounceDistanceFade = 1.0 - smoothstep(1.2, 6.0, clampedFootprint);
    const float primaryBounceReach = 1.0 - smoothstep(0.0, 5.5, max(primaryInsetMeters, 0.0));
    const float secondaryBounceReach =
        (1.0 - smoothstep(0.0, 2.2, max(secondaryInsetMeters, 0.0))) * secondaryCrackActivation *
        secondaryVisibility * 0.65;
    const float rimBounceProximity =
        saturate(max(primaryBounceReach, secondaryBounceReach)) * solidMask * rimBounceDistanceFade * meltGlowScale;
    if (rimBounceProximity <= 1.0e-3) {
        return float3(0.0, 0.0, 0.0);
    }
    const float bounceSourceKelvin = lerp(meanRiftKelvin, localRiftKelvin, 0.35);
    const float3 riftEmissionRadiance = resolveSurfaceEmissionRadiance(bounceSourceKelvin, float4(0.0, 0.0, 0.0, 0.0));
    const float wallFacing = saturate(0.30 + 0.70 * dot(resolvedNormalUnit, wallTangentUnit));
    const float bounceStrength = lerp(1.25, 1.80, cliffRimBand);
    return resolvedAlbedoRgb * riftEmissionRadiance * (bounceStrength * rimBounceProximity * wallFacing);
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
    const float youngSlabKelvin = min(bulkTemperatureKelvin, clamp(bulkTemperatureKelvin * 0.54, 920.0, 1260.0));
    const float midSlabKelvin = min(youngSlabKelvin, clamp(bulkTemperatureKelvin * 0.44, 780.0, 1080.0));
    const float oldSlabKelvin = min(midSlabKelvin, clamp(bulkTemperatureKelvin * 0.34, 620.0, 880.0));
    const float clampedAgeUnit = saturate(slabAgeUnit);
    return clampedAgeUnit < 0.5 ? lerp(youngSlabKelvin, midSlabKelvin, clampedAgeUnit * 2.0)
                                : lerp(midSlabKelvin, oldSlabKelvin, (clampedAgeUnit - 0.5) * 2.0);
}

float evaluateSlabWallAndTopTemperatureKelvin(
    float slabElevationFactor, float slabTopKelvin, float riftKelvin, float bulkTemperatureKelvin
) {
    const float rimLowerLipKelvin =
        clamp(clamp(bulkTemperatureKelvin * 0.72, 1250.0, 1680.0), slabTopKelvin, riftKelvin);
    const float rimMidWallKelvin =
        clamp(clamp(bulkTemperatureKelvin * 0.58, 1020.0, 1380.0), slabTopKelvin, rimLowerLipKelvin);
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
        computeUnifiedMagmaWienMeanKelvin(bulkTemperatureKelvin * 0.71, bulkTemperatureKelvin * 0.90, 0.70);
    return computeUnifiedMagmaWienMeanKelvin(clotAndBodyWienKelvin, bulkTemperatureKelvin, 0.18);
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

    const float moltenBodySignal = saturate(0.5 + 0.5 * (0.62 * primaryConvectionNoise.x + 0.38 * secondaryConvectionNoise.y));
    const float moltenBodyRatio = lerp(0.86, 0.93, moltenBodySignal);

    const float skinClotSignal = -0.68 * primaryConvectionNoise.y + 0.32 * secondaryConvectionNoise.z;
    const float skinClotMask = smoothstep(0.18, 0.58, skinClotSignal) * (1.0 - upwellingVeinWeight);
    const float skinClotRatio = lerp(0.76, 0.66, saturate((skinClotSignal - 0.18) / 0.55));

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
    float visibilityWeight, float elapsedSeconds, float bulkTemperatureKelvin, float meanRiftKelvin,
    float superheatSurvival, inout float accumulatedTemperatureKelvin, inout float accumulatedSolidMask,
    inout float accumulatedWeight
) {
    const UnifiedMagmaVoronoiCellHit coarseHit = evaluateUnifiedMagmaVoronoiCell(
        anchorCellBase, anchorFractionBase, deltaWorldMeters, ratioNumerator, ratioDenominator, cellScaleMeters,
        scaleSeed);
    const float coarseSlabFactor = smoothstep(0.0, max(wallWidthMeters, 1.35 * clampedFootprint),
                                              coarseHit.edgeDistanceMeters - riftHalfWidthMeters);
    const float coarseSlabAgeUnit = resolveDynamicSlabAgeUnit(coarseHit.cellHash, 10.0, elapsedSeconds);
    const float coarseSlabTopKelvin = evaluatePerSlabTopTemperatureKelvin(coarseSlabAgeUnit, bulkTemperatureKelvin);
    const float coarseTemperatureKelvin = lerp(
        meanRiftKelvin,
        evaluateSlabWallAndTopTemperatureKelvin(coarseSlabFactor, coarseSlabTopKelvin, meanRiftKelvin,
                                                bulkTemperatureKelvin),
        superheatSurvival);
    accumulatedTemperatureKelvin += coarseTemperatureKelvin * visibilityWeight;
    accumulatedSolidMask += saturate(coarseSlabFactor * superheatSurvival) * visibilityWeight;
    accumulatedWeight += visibilityWeight;
}
