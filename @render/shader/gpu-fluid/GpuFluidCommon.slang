// Shared GPU vertex payload (80 bytes = 5 float4 words), batch/pass uniforms, and cancellation-free gnomonic
// projection for per-tile archetype FluidChannel opaque and translucent passes.
#pragma once

#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "world/OctahedralNormalEncoding.slang"

struct ArchetypeFluidBatchUniforms {
    uint baseVertexOffset;
    uint reservedZero;
    uint reservedOne;
    uint reservedTwo;
};

struct ArchetypeTranslucentFluidPassUniforms {
    // xy: viewport origin in target pixels, zw: inverse opaque depth texture dimensions (1 / width, 1 / height).
    float4 viewportOriginAndInverseDepthSize;
    // x: nearPlaneMeters, y: farPlaneMeters, z: useLinearHdrOutput (> 0.5), w: hasOpaqueSceneCopies (> 0.5).
    float4 projectionNearFarAndOutputFlags;
    // xyz: camera look unit vector in local chart axes, w: reserved.
    float4 cameraLookChartAndReserved;
    // x: baseVertexOffset, y: viewportWidthPixels, z: viewportHeightPixels, w: reserved.
    uint4 viewportSizeAndOffsets;
    // x: nearPlaneMeters, y: farPlaneMeters, z: log2(far / near), w: active ? (1 / log2(far / near)) : 0.
    float4 volumetricFogDepthDistribution;
};

struct ArchetypeFluidVertexOutput {
    precise float4 clipPosition : SV_Position;
    float3 worldCurvedNormal : TEXCOORD0;
    float3 materialCoordinatesMeters : TEXCOORD1;
    float3 surfaceOffsetFromEyeMeters : TEXCOORD2;
    // x: fluidDepthMeters, y: fluidTemperatureKelvin, z: fluidMeltFraction, w: surfaceIceCoverFraction.
    float4 fluidStateChannels : TEXCOORD3;
    // xyz: opticalAbsorptionRgb [1/m], w: fluidPresenceWeight in [0, 1].
    float4 opticalAbsorptionAndPresence : TEXCOORD4;
    // x: coolingCrustSkinFraction, y: flowVelocityMetersPerSecond, z: bedElevationMeters, w: peakWavePeriodSeconds.
    float4 crustVelocityAndBedElevation : TEXCOORD5;
    // x: verticalWaveDisplacementMeters, y: localWaveExposure, z: effectiveWaveHeightMeters, w: waveSteepnessSignal.
    float4 oceanWaveDisplacementAndState : TEXCOORD6;
    // xy: dominant wave/flow unit vector (east, south), z: estuaryPlumeTurbidity, w: terrestrialFluidFraction.
    float4 dominantWaveDirectionAndEstuary : TEXCOORD7;
    // x: obstaclePillowFoam, y: downstreamWakeCalm, z: confluenceShearFactor, w: bendOuterThalwegFactor.
    float4 flowDynamicsChannels : TEXCOORD8;
};

struct ArchetypeFluidGnomonicProjection {
    float3 eyeRelativePointMeters;
    float3 projectedPointMeters;
    float3 eastTangentUnit;
    float3 outwardUnit;
    float3 southTangentUnit;
};

// Cancellation-free spherical gnomonic chart projection preserving millimeter accuracy across planetary radii.
ArchetypeFluidGnomonicProjection evaluateArchetypeFluidGnomonicProjection(
    float2 chartMeters, float elevationMeters, float4 eyeMetersAndRadius
) {
    const float planetRadiusMeters = max(eyeMetersAndRadius.w, 1.0);
    const float2 scaledChart = chartMeters / planetRadiusMeters;
    const float squaredOffset = dot(scaledChart, scaledChart);
    const float lengthFactor = sqrt(1.0 + squaredOffset);
    const float inverseLengthFactor = 1.0 / lengthFactor;
    const float radialDropFactor = squaredOffset * inverseLengthFactor / (1.0 + lengthFactor);
    const float3 outwardUnit = float3(scaledChart.x, 1.0, scaledChart.y) * inverseLengthFactor;
    const float3 eyeRelativePointMeters = float3(
        (chartMeters.x + scaledChart.x * elevationMeters) * inverseLengthFactor - eyeMetersAndRadius.x,
        (elevationMeters - eyeMetersAndRadius.y) - (planetRadiusMeters + elevationMeters) * radialDropFactor,
        (chartMeters.y + scaledChart.y * elevationMeters) * inverseLengthFactor - eyeMetersAndRadius.z);
    float3 eastTangentUnit;
    float3 southTangentUnit;
    buildSafeChartCurvedTangentBasis(outwardUnit, eastTangentUnit, southTangentUnit);

    ArchetypeFluidGnomonicProjection result;
    result.eyeRelativePointMeters = eyeRelativePointMeters;
    result.projectedPointMeters = eyeRelativePointMeters + eyeMetersAndRadius.xyz;
    result.eastTangentUnit = eastTangentUnit;
    result.outwardUnit = outwardUnit;
    result.southTangentUnit = southTangentUnit;
    return result;
}

static const uint archetypeFluidGridPointsPerSide = 33u;
static const uint archetypeFluidCellsPerSide = 32u;
static const uint archetypeFluidSurfaceVertexCountPerTile = 1089u;

// Maps clockwise perimeter skirt vertex offset (0..63) back to its matching top border grid vertex (0..288)
// so skirt bottom vertices evaluate bitwise-identical 3D wave displacement and surface elevation as the top edge.
uint resolveFluidSkirtTopVertexIdentifier(uint skirtOffset) {
    if (skirtOffset < archetypeFluidCellsPerSide) {
        return skirtOffset;
    }
    if (skirtOffset < 2u * archetypeFluidCellsPerSide) {
        return (skirtOffset - archetypeFluidCellsPerSide) * archetypeFluidGridPointsPerSide + archetypeFluidCellsPerSide;
    }
    if (skirtOffset < 3u * archetypeFluidCellsPerSide) {
        return archetypeFluidCellsPerSide * archetypeFluidGridPointsPerSide +
               (archetypeFluidCellsPerSide - (skirtOffset - 2u * archetypeFluidCellsPerSide));
    }
    return (archetypeFluidCellsPerSide - (skirtOffset - 3u * archetypeFluidCellsPerSide)) *
           archetypeFluidGridPointsPerSide;
}

ArchetypeFluidVertexOutput buildArchetypeFluidVertexOutput(
    float4 chartPositionAndDepthMeters, float4 chartNormalAndTemperatureKelvin,
    float4 meltIcePresenceAndVelocity, float4 opticalAbsorptionAndCrustSkin,
    float4 oceanWaveStateAndDirectionChart, PlanetSurfaceUniforms uniforms, float skirtDropMeters = 0.0
) {
    const float2 chartMeters = chartPositionAndDepthMeters.xz;
    const float fluidElevationMeters = chartPositionAndDepthMeters.y;
    const float projectedElevationMeters = fluidElevationMeters - max(skirtDropMeters, 0.0);
    const float fluidDepthMeters = max(chartPositionAndDepthMeters.w, 0.0);
    const float3 chartNormalRaw = chartNormalAndTemperatureKelvin.xyz;
    const float chartNormalLength = length(chartNormalRaw);
    const float3 chartUnitNormal =
        chartNormalLength > 1.0e-5 ? (chartNormalRaw / chartNormalLength) : float3(0.0, 1.0, 0.0);

    const float planetRadiusMeters = max(uniforms.eyeMetersAndRadius.w, 1.0);
    const ArchetypeFluidGnomonicProjection projection =
        evaluateArchetypeFluidGnomonicProjection(chartMeters, projectedElevationMeters, uniforms.eyeMetersAndRadius);
    const float3 curvedNormalUnit = normalize(
        chartUnitNormal.x * projection.eastTangentUnit + chartUnitNormal.y * projection.outwardUnit +
        chartUnitNormal.z * projection.southTangentUnit);

    ArchetypeFluidVertexOutput output;
    output.clipPosition = mul(uniforms.viewProjection, float4(projection.eyeRelativePointMeters, 1.0));
    output.worldCurvedNormal = curvedNormalUnit;
    output.materialCoordinatesMeters = float3(chartMeters.x, fluidElevationMeters, chartMeters.y);
    output.surfaceOffsetFromEyeMeters = projection.eyeRelativePointMeters;
    output.fluidStateChannels = float4(
        fluidDepthMeters, chartNormalAndTemperatureKelvin.w,
        saturate(meltIcePresenceAndVelocity.x), saturate(meltIcePresenceAndVelocity.y));
    output.opticalAbsorptionAndPresence = float4(
        max(opticalAbsorptionAndCrustSkin.xyz, float3(0.0, 0.0, 0.0)), saturate(meltIcePresenceAndVelocity.z));
    output.crustVelocityAndBedElevation = float4(
        saturate(opticalAbsorptionAndCrustSkin.w), max(meltIcePresenceAndVelocity.w, 0.0),
        fluidElevationMeters - fluidDepthMeters, max(oceanWaveStateAndDirectionChart.y, 0.0));
    output.oceanWaveDisplacementAndState = float4(0.0, 0.0, max(oceanWaveStateAndDirectionChart.x, 0.0), 0.0);
    output.dominantWaveDirectionAndEstuary = float4(oceanWaveStateAndDirectionChart.zw, 0.0, 0.0);
    output.flowDynamicsChannels = float4(0.0, 0.0, 0.0, 0.5);
    return output;
}
