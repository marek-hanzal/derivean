// Shared GPU-Driven Fluid Meshlet schemas and 15-ring concentric slot mapping (0.5 m .. 524 km).
#pragma once

#include "gpu-meshlets/GpuTerrainMeshletShared.slang"
#include "visibility-buffer/VisibilityBufferCommon.slang"

static const uint gpuFluidMeshletRingGridSide = 16u;
static const uint gpuFluidMeshletInnerHoleSide = 8u;
static const uint gpuFluidMeshletRingZeroCount = 256u;
static const uint gpuFluidMeshletOuterRingCount = 192u;
static const uint gpuFluidMeshletRingCount = 15u;
static const uint gpuFluidMeshletTotalCount = 2944u;
static const uint gpuFluidMeshletVertexByteStride = 48u;

static const uint gpuFluidKindEmpty = 0u;
static const uint gpuFluidKindTranslucent = 1u;
static const uint gpuFluidKindOpaque = 2u;
// Matches surfaceConsolidatedSeaIceThreshold in @engine/src/surface-relief/constant/SurfaceMatterClassConstants.hpp.
static const float gpuFluidConsolidatedSeaIceThreshold = 0.50;

// Matches C++ GpuFluidMeshletVertex (48 bytes = 3 x 16B std140, -40% VRAM & vertex bandwidth vs 80B).
struct GpuFluidMeshletVertex {
    float4 chartPositionAndDepthMeters;
    // x: snorm16x2 octahedral chart normal, y: f16x2(temperatureKelvin, flowVelocityMetersPerSecond),
    // z: unorm8x4(meltFraction, iceCoverFraction, fluidPresence, coolingCrustOrAeration),
    // w: f16x2(oceanSignificantWaveHeightMeters, oceanPeakWavePeriodSeconds).
    uint4 packedNormalThermalAndState;
    // x: f16x2(opticalAbsorption.rg),
    // y: f16(opticalAbsorption.b) | unorm8(estuaryPlumeTurbidity) << 16 | unorm8(terrestrialFluidFraction) << 24,
    // z: f16x2(dominantWaveDirectionChart.xy),
    // w: unorm8x4(obstaclePillowFoam, downstreamWakeCalm, confluenceShearFactor, bendOuterThalwegFactor).
    uint4 packedOpticsAndWaveDirection;
};

GpuFluidMeshletVertex packGpuFluidMeshletVertex(
    float4 chartPositionAndDepthMeters, float3 chartNormalUnit, float temperatureKelvin, float meltFraction,
    float iceCoverFraction, float fluidPresence, float flowVelocityMetersPerSecond, float3 opticalAbsorptionRgb,
    float coolingCrustOrAeration, float4 oceanWaveStateAndDirectionChart,
    float4 flowDynamicsChannels = float4(0.0, 0.0, 0.0, 0.5), float estuaryPlumeTurbidity = 0.0,
    float terrestrialFluidFraction = 0.0
) {
    const uint halfAbsorptionBlue = f32tof16(clamp(opticalAbsorptionRgb.z, -65000.0, 65000.0)) & 0xFFFFu;
    const uint quantizedPlume = uint(round(saturate(estuaryPlumeTurbidity) * 255.0)) & 0xFFu;
    const uint quantizedTerrestrial = uint(round(saturate(terrestrialFluidFraction) * 255.0)) & 0xFFu;
    GpuFluidMeshletVertex vertex;
    vertex.chartPositionAndDepthMeters = chartPositionAndDepthMeters;
    vertex.packedNormalThermalAndState = uint4(
        packOctahedralUnitNormalSnorm16(chartNormalUnit),
        packHalf2Words(float2(temperatureKelvin, flowVelocityMetersPerSecond)),
        packUnorm8x4Words(float4(meltFraction, iceCoverFraction, fluidPresence, coolingCrustOrAeration)),
        packHalf2Words(oceanWaveStateAndDirectionChart.xy));
    vertex.packedOpticsAndWaveDirection = uint4(
        packHalf2Words(opticalAbsorptionRgb.xy),
        halfAbsorptionBlue | (quantizedPlume << 16u) | (quantizedTerrestrial << 24u),
        packHalf2Words(oceanWaveStateAndDirectionChart.zw),
        packUnorm8x4Words(flowDynamicsChannels));
    return vertex;
}

void unpackGpuFluidMeshletVertexAttributes(
    GpuFluidMeshletVertex vertex, out float4 chartNormalAndTemperatureKelvinOut,
    out float4 meltIcePresenceAndVelocityOut, out float4 opticalAbsorptionAndCrustSkinOut,
    out float4 oceanWaveStateAndDirectionChartOut
) {
    const float3 chartNormalUnit = unpackOctahedralUnitNormalSnorm16(vertex.packedNormalThermalAndState.x);
    const float2 temperatureAndVelocity = unpackHalf2Words(vertex.packedNormalThermalAndState.y);
    const float4 stateChannels = unpackUnorm8x4Words(vertex.packedNormalThermalAndState.z);
    const float2 waveHeightAndPeriod = unpackHalf2Words(vertex.packedNormalThermalAndState.w);
    const float2 absorptionRedGreen = unpackHalf2Words(vertex.packedOpticsAndWaveDirection.x);
    const float absorptionBlue = f16tof32(vertex.packedOpticsAndWaveDirection.y & 0xFFFFu);
    const float2 waveDirection = unpackHalf2Words(vertex.packedOpticsAndWaveDirection.z);

    chartNormalAndTemperatureKelvinOut = float4(chartNormalUnit, temperatureAndVelocity.x);
    meltIcePresenceAndVelocityOut = float4(stateChannels.x, stateChannels.y, stateChannels.z, temperatureAndVelocity.y);
    opticalAbsorptionAndCrustSkinOut =
        float4(absorptionRedGreen.x, absorptionRedGreen.y, absorptionBlue, stateChannels.w);
    oceanWaveStateAndDirectionChartOut =
        float4(waveHeightAndPeriod.x, waveHeightAndPeriod.y, waveDirection.x, waveDirection.y);
}

void unpackGpuFluidMeshletFlowDynamics(GpuFluidMeshletVertex vertex, out float4 flowDynamicsChannelsOut,
                                       out float estuaryPlumeTurbidityOut, out float terrestrialFluidFractionOut) {
    flowDynamicsChannelsOut = unpackUnorm8x4Words(vertex.packedOpticsAndWaveDirection.w);
    estuaryPlumeTurbidityOut = float((vertex.packedOpticsAndWaveDirection.y >> 16u) & 0xFFu) * (1.0 / 255.0);
    terrestrialFluidFractionOut = float((vertex.packedOpticsAndWaveDirection.y >> 24u) & 0xFFu) * (1.0 / 255.0);
}

float unpackGpuFluidMeshletPresence(GpuFluidMeshletVertex vertex) {
    return float((vertex.packedNormalThermalAndState.z >> 16u) & 0xFFu) * (1.0 / 255.0);
}

// Matches C++ GpuFluidMeshletDescriptor (48 bytes = 3 x float4).
struct GpuFluidMeshletDescriptor {
    float4 projectedBoundingSphere;
    float4 chartOriginEdgeAndRing;
    uint4 fluidKindAndFlags;
};

// Matches C++ GpuFluidMeshletBuildUniforms (512 bytes = 32 x 16B std140).
struct GpuFluidMeshletBuildUniforms {
    GpuTerrainMeshletRingConfiguration rings[15];
    uint4 dirtyRingMaskAndCounts;
    float4 planetRadiusAndReserved;
};

// Matches C++ GpuFluidMeshletCullUniforms (320 bytes = 20 x 16B std140).
struct GpuFluidMeshletCullUniforms {
    float4x4 cullViewProjection;
    float4x4 hiZViewProjection;
    float4 frustumPlanes[6];
    float4 eyeProjectedMetersAndRadius;
    uint4 hiZDimensionsAndTargetKind;
    uint4 bufferOffsetsAndCounts;
    float4 hiZViewportOriginAndScaleNormalized;
    // x = nearPlaneMeters, y = farPlaneMeters, z = hiZEnabled (0 or 1), w = depthBias.
    float4 hiZNearFarAndOptions;
    // xyz = currentEyeProjectedMeters - hiZReferenceEyeProjectedMeters, w = guardBandPixels.
    float4 hiZEyeDeltaAndGuardBandPixels;
};

// Matches C++ GpuFluidIndirectDrawUniforms (16 bytes, std140).
struct GpuFluidIndirectDrawUniforms {
    uint4 visibleBaseOffsetAndReserved;
};

void decodeFluidMeshletRingSlot(uint meshletIndex, GpuFluidMeshletBuildUniforms buildUniforms,
                                out uint ringIndexOut, out uint localMeshletXOut, out uint localMeshletZOut) {
    const uint slotInRing =
        meshletIndex < gpuFluidMeshletRingZeroCount
            ? meshletIndex
            : ((meshletIndex - gpuFluidMeshletRingZeroCount) % gpuFluidMeshletOuterRingCount);
    ringIndexOut = meshletIndex < gpuFluidMeshletRingZeroCount
                       ? 0u
                       : (1u + ((meshletIndex - gpuFluidMeshletRingZeroCount) / gpuFluidMeshletOuterRingCount));
    const uint4 holeBounds = buildUniforms.rings[min(ringIndexOut, gpuFluidMeshletRingCount - 1u)].holeBoundsMeshlets;
    decodeConcentricRingMeshletCoordinate(ringIndexOut, slotInRing, gpuFluidMeshletRingGridSide,
                                          gpuFluidMeshletInnerHoleSide, holeBounds, localMeshletXOut,
                                          localMeshletZOut);
}
