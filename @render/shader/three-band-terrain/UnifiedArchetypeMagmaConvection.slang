// Per-slab thermal profiles, 555 nm Wien photometric means, directional flowing molten currents, boiling upwelling
// plumes, live drifting founder skin rafts in open pools, and incandescent rift rim-bounce shared across all LODs.
// References: Planck (1901); Hon et al. (1994); Solomatov (2000); Flynn et al. (1993); Spampinato et al. (2008).
#pragma once

#include "planet-surface/SurfaceEmissionRadiance.slang"
#include "three-band-terrain/UnifiedArchetypeMagmaLattice.slang"

float3 resolveUnifiedMagmaRiftRimBounce(
    float primaryInsetMeters, float secondaryInsetMeters, float secondaryCrackActivation, float secondaryVisibility,
    float solidMask, float clampedFootprint, float meltGlowScale, float meanRiftKelvin, float localRiftKelvin,
    float cliffRimBand, float upwellingIntensity, float subductionOverflowMask, float3 resolvedNormalUnit,
    float3 radialUpUnit, float3 wallTangentUnit, float3 resolvedAlbedoRgb
) {
    const float rimBounceDistanceFade = 1.0 - smoothstep(1.8, 12.0, clampedFootprint);
    const float activeMask = solidMask * rimBounceDistanceFade * meltGlowScale;
    if (activeMask <= 1.0e-3) {
        return float3(0.0, 0.0, 0.0);
    }
    const float primaryBounceReach = 1.0 - smoothstep(0.0, 5.2, max(primaryInsetMeters, 0.0));
    const float secondaryBounceReach =
        (1.0 - smoothstep(0.0, 2.2, max(secondaryInsetMeters, 0.0))) * secondaryCrackActivation *
        secondaryVisibility * 0.65;
    const float rimBounceProximity = saturate(max(max(primaryBounceReach, secondaryBounceReach), 0.72 * subductionOverflowMask));
    const float bounceSourceKelvin = lerp(meanRiftKelvin, localRiftKelvin, 0.55);
    const float3 riftEmissionRadiance = resolveSurfaceEmissionRadiance(bounceSourceKelvin, float4(0.0, 0.0, 0.0, 0.0));
    const float wallFacing = saturate(0.24 + 0.76 * dot(resolvedNormalUnit, wallTangentUnit));
    const float upwardFacing = saturate(0.25 + 0.75 * dot(resolvedNormalUnit, radialUpUnit));
    const float bounceStrength = lerp(1.55, 3.10, cliffRimBand) * (1.0 + 0.35 * upwellingIntensity);
    const float directionalRimBounce = bounceStrength * rimBounceProximity * wallFacing;
    const float overheadVolcanicWrap = 0.14 * rimBounceProximity * upwardFacing * lerp(0.45, 1.0, wallFacing);
    return resolvedAlbedoRgb * riftEmissionRadiance * (activeMask * (directionalRimBounce + overheadVolcanicWrap));
}

struct UnifiedMagmaGapConvectionSample {
    float activeChannelKelvin;
    float3 moltenWaveTiltChart;
    float3 linearAlbedoRgb;
    float roughness;
    float driftingRaftMask;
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
    const float youngSlabKelvin = min(bulkTemperatureKelvin, clamp(bulkTemperatureKelvin * 0.64, 860.0, 1680.0));
    const float midSlabKelvin = min(youngSlabKelvin, clamp(bulkTemperatureKelvin * 0.52, 700.0, 1420.0));
    const float oldSlabKelvin = min(midSlabKelvin, clamp(bulkTemperatureKelvin * 0.42, 560.0, 1200.0));
    const float clampedAgeUnit = saturate(slabAgeUnit);
    return clampedAgeUnit < 0.5 ? lerp(youngSlabKelvin, midSlabKelvin, clampedAgeUnit * 2.0)
                                : lerp(midSlabKelvin, oldSlabKelvin, (clampedAgeUnit - 0.5) * 2.0);
}

float evaluateSlabCenterConductionScale(float insetMeters, float marginConductionReachMeters) {
    return lerp(1.0, 0.93, smoothstep(0.0, marginConductionReachMeters, max(insetMeters, 0.0)));
}

float evaluateSlabTopWithHairlineVeinsKelvin(
    float baseSlabTopKelvin, float localRiftKelvin, float bulkTemperatureKelvin, float slabAgeUnit,
    float secondaryEdgeDistanceMeters, float secondaryVisibility, float fineMicroFade, float meltGlowScale,
    float clampedFootprint, float roughnessNoiseX, float fineMicroNoiseZ, float elapsedSeconds
) {
    const float youngPlateFactor = 1.0 - smoothstep(0.0, 0.62, slabAgeUnit);
    const float hairlineWidthMeters = max(0.36, 1.25 * clampedFootprint);
    const float livePulse = 0.75 + 0.25 * sin(elapsedSeconds * 0.65 + roughnessNoiseX * 5.0);
    const float warpedSubEdgeMeters = max(0.0, secondaryEdgeDistanceMeters + fineMicroNoiseZ * 0.16 * fineMicroFade);
    const float hairlineCrackGlow = (1.0 - smoothstep(0.0, hairlineWidthMeters, warpedSubEdgeMeters)) *
                                    youngPlateFactor * secondaryVisibility * meltGlowScale * livePulse;
    const float creviceGlow = (1.0 - smoothstep(-0.80, -0.44, roughnessNoiseX + 0.34 * fineMicroNoiseZ * fineMicroFade)) *
                              youngPlateFactor * fineMicroFade * meltGlowScale * 0.48 * livePulse;
    const float hairlineTargetKelvin =
        clamp(bulkTemperatureKelvin * 0.86, baseSlabTopKelvin, max(baseSlabTopKelvin, localRiftKelvin));
    return lerp(baseSlabTopKelvin, hairlineTargetKelvin, saturate(max(hairlineCrackGlow, creviceGlow)));
}

float evaluateSlabWallAndTopTemperatureKelvin(
    float slabElevationFactor, float slabTopKelvin, float riftKelvin, float bulkTemperatureKelvin,
    float subductionOverflowMask
) {
    const float upperRiftKelvin = max(slabTopKelvin, riftKelvin);
    const float rimLowerLipKelvin =
        clamp(clamp(bulkTemperatureKelvin * 0.88, 1280.0, 2120.0), slabTopKelvin, upperRiftKelvin);
    const float rimMidWallKelvin =
        clamp(clamp(bulkTemperatureKelvin * 0.75, 1040.0, 1850.0), slabTopKelvin, rimLowerLipKelvin);
    float resolvedKelvin = lerp(riftKelvin, rimLowerLipKelvin, smoothstep(0.02, 0.28, slabElevationFactor));
    resolvedKelvin = lerp(resolvedKelvin, rimMidWallKelvin, smoothstep(0.24, 0.64, slabElevationFactor));
    resolvedKelvin = lerp(resolvedKelvin, slabTopKelvin, smoothstep(0.58, 0.88, slabElevationFactor));
    return lerp(resolvedKelvin, riftKelvin, 0.78 * subductionOverflowMask);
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
        computeUnifiedMagmaWienMeanKelvin(bulkTemperatureKelvin * 0.90, bulkTemperatureKelvin * 0.97, 0.76);
    return computeUnifiedMagmaWienMeanKelvin(clotAndBodyWienKelvin, bulkTemperatureKelvin, 0.30);
}

// Evaluates lively directional convective melt flow (0.9..1.8 m/s), boiling upwelling pulses, and live drifting
// red-hot foundering crust fragments gliding across open 25..90 m upwelling pools with zero static-wall mismatch.
UnifiedMagmaGapConvectionSample evaluateUnifiedMagmaGapConvection(
    int3 anchorCellBase, float3 anchorFractionBase, float3 deltaWorldMeters, float3 convectiveFlowDirectionWorld,
    float upwellingPoolMask, float upwellingIntensity, uint2 planetSeed, float elapsedSeconds,
    float bulkTemperatureKelvin, float3 chartEastWorld, float3 chartUpWorld, float3 chartSouthWorld,
    float3 radialUpUnit, float clampedFootprint
) {
    // Coherent convective current advection along macro flow vector (1.35 m/s primary, 2.10 m/s boiling filaments).
    const float3 primaryAdvectionOffset = -convectiveFlowDirectionWorld * (elapsedSeconds * 1.35);
    const float3 secondaryAdvectionOffset =
        -convectiveFlowDirectionWorld * (elapsedSeconds * 2.10) +
        cross(convectiveFlowDirectionWorld, float3(0.0, 1.0, 0.0)) * (elapsedSeconds * 0.55);
    const float3 primaryConvectionNoise = evaluateUnifiedMagmaVectorNoiseThreeDimensional(
        anchorCellBase, anchorFractionBase, deltaWorldMeters + primaryAdvectionOffset, 2, 1, 5.25,
        planetSeed ^ uint2(0x434F4E31u, 0x4D4F4C54u));
    const float3 secondaryConvectionNoise = evaluateUnifiedMagmaVectorNoiseThreeDimensional(
        anchorCellBase, anchorFractionBase, deltaWorldMeters + secondaryAdvectionOffset, 5, 1, 2.10,
        planetSeed ^ uint2(0x434F4E32u, 0x4D4F4C54u));

    const float veinRidgeDistance = abs(primaryConvectionNoise.z + 0.52 * secondaryConvectionNoise.x);
    const float boilPulse = 0.62 + 0.38 * sin(elapsedSeconds * 1.25 - primaryConvectionNoise.x * 5.2);
    const float upwellingVeinWeight =
        (1.0 - smoothstep(0.02, 0.24, veinRidgeDistance)) *
        smoothstep(-0.32, 0.28, primaryConvectionNoise.y + 0.30 * upwellingPoolMask) * boilPulse;

    // Preserve vivid fiery vermilion-to-gold internal current structure inside open pools (zero flat white-out).
    const float moltenBodySignal =
        saturate(0.5 + 0.5 * (0.56 * primaryConvectionNoise.x + 0.44 * secondaryConvectionNoise.y));
    const float moltenBodyRatio = lerp(0.89, 0.96, moltenBodySignal);

    const float skinClotSignal = -0.60 * primaryConvectionNoise.y + 0.40 * secondaryConvectionNoise.z;
    const float skinClotMask =
        smoothstep(0.14, 0.58, skinClotSignal) * (1.0 - upwellingVeinWeight) * (1.0 - 0.32 * upwellingPoolMask);
    const float skinClotRatio = lerp(0.87, 0.77, saturate((skinClotSignal - 0.14) / 0.52));

    // Inside broad open upwelling pools, render drifting red-hot foundering crust fragments gliding at ~0.85 m/s!
    float driftingRaftMask = 0.0;
    float driftingRaftTemperatureRatio = 0.70;
    const float poolRaftVisibility = smoothstep(0.32, 0.68, upwellingPoolMask) * (1.0 - smoothstep(1.8, 7.5, clampedFootprint));
    if (poolRaftVisibility > 1.0e-3) {
        const float3 driftOffsetMeters = -convectiveFlowDirectionWorld * (elapsedSeconds * 0.85);
        const UnifiedMagmaVoronoiCellHit driftingHit = evaluateUnifiedMagmaVoronoiCell(
            anchorCellBase, anchorFractionBase, deltaWorldMeters + driftOffsetMeters + primaryConvectionNoise * 0.95,
            1, 1, 10.5, planetSeed ^ uint2(0x44524654u, 0x4D4F4C54u));
        const float fragmentPhase =
            6.2831853 * magmaHashToUnitFloat(advanceMagmaSplitMix64(driftingHit.cellHash ^ uint2(0xA24BAED4u, 0x963EE407u)));
        const float founderingWave = 0.5 + 0.5 * sin(elapsedSeconds * 0.58 + fragmentPhase);
        const float fragmentSurvival = smoothstep(0.28, 0.76, founderingWave) * (1.0 - 0.55 * upwellingPoolMask);
        const float driftingInset = driftingHit.edgeDistanceMeters - lerp(3.3, 1.45, fragmentSurvival);
        driftingRaftMask =
            smoothstep(0.0, max(0.50, 1.4 * clampedFootprint), driftingInset) * poolRaftVisibility *
            smoothstep(0.15, 0.55, fragmentSurvival);
        driftingRaftTemperatureRatio = lerp(0.82, 0.60, fragmentSurvival);
    }

    float channelTemperatureRatio = lerp(moltenBodyRatio, skinClotRatio, skinClotMask);
    channelTemperatureRatio = lerp(channelTemperatureRatio, 1.00, saturate(upwellingVeinWeight + 0.16 * upwellingPoolMask));
    channelTemperatureRatio = lerp(channelTemperatureRatio, driftingRaftTemperatureRatio, driftingRaftMask);

    const float3 waveWorldVector =
        primaryConvectionNoise * (0.36 + 0.22 * upwellingIntensity) + secondaryConvectionNoise * 0.22;
    const float3 waveChartVector =
        projectWorldVectorToChartSpace(waveWorldVector, chartEastWorld, chartUpWorld, chartSouthWorld);
    const float3 waveTangentTilt = waveChartVector - radialUpUnit * dot(waveChartVector, radialUpUnit);

    UnifiedMagmaGapConvectionSample sample;
    sample.activeChannelKelvin = bulkTemperatureKelvin * channelTemperatureRatio;
    sample.moltenWaveTiltChart = waveTangentTilt;
    sample.linearAlbedoRgb = lerp(
        lerp(float3(0.055, 0.042, 0.036), float3(0.064, 0.054, 0.050), skinClotMask),
        float3(0.084, 0.072, 0.066), driftingRaftMask);
    sample.roughness = lerp(lerp(lerp(0.24, 0.20, skinClotMask), 0.14, upwellingVeinWeight), 0.68, driftingRaftMask);
    sample.driftingRaftMask = driftingRaftMask;
    return sample;
}
