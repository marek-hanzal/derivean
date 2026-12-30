// Shared planetary gnomonic chart projection, octahedral normal decoding (Cigolle et al. 2014), and continuous 13-class
// surface matter weight decomposition shared bit-for-bit across Band A Sparse SDF, Band B/C GPU Meshlets, GPU Fluid,
// and Cascade Shadow Passes.
#pragma once

#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "planet-surface/SurfaceMatterClassTable.slang"

struct TerrainDepthOnlyVertexOutput {
    precise float4 clipPosition : SV_Position;
};

// Decodes a 3D chart-space unit normal from its float32 octahedral projection (Cigolle et al. 2014; docs/credits.md).
float3 decodeOctahedralChartUnitNormal(float2 encodedNormal) {
    float3 normal = float3(encodedNormal.x, 1.0 - abs(encodedNormal.x) - abs(encodedNormal.y), encodedNormal.y);
    if (normal.y < 0.0) {
        const float2 folded = (1.0 - abs(normal.zx)) * float2(normal.x >= 0.0 ? 1.0 : -1.0,
                                                              normal.z >= 0.0 ? 1.0 : -1.0);
        normal.x = folded.x;
        normal.z = folded.y;
    }
    return normalize(normal);
}

// Cancellation-free gnomonic projection from chart (east, south, elevation) to planet-anchor-projected space.
float3 projectPlanetChartPointToAnchorMeters(float planetRadiusMeters, float2 chartMeters, float elevationMeters,
                                             out float3 outwardUnitOut) {
    const float safeRadiusMeters = max(planetRadiusMeters, 1.0);
    const float2 scaledChart = chartMeters / safeRadiusMeters;
    const float squaredOffset = dot(scaledChart, scaledChart);
    const float lengthFactor = sqrt(1.0 + squaredOffset);
    const float inverseLengthFactor = 1.0 / lengthFactor;
    const float radialDropFactor = squaredOffset * inverseLengthFactor / (1.0 + lengthFactor);
    outwardUnitOut = float3(scaledChart.x, 1.0, scaledChart.y) * inverseLengthFactor;
    return float3(
        (chartMeters.x + scaledChart.x * elevationMeters) * inverseLengthFactor,
        elevationMeters - (safeRadiusMeters + elevationMeters) * radialDropFactor,
        (chartMeters.y + scaledChart.y * elevationMeters) * inverseLengthFactor);
}

// Cancellation-free gnomonic projection shared bit-for-bit across depth-only, visibility, GPU meshlets, and Sparse SDF.
float3 projectPlanetChartPointToEyeRelativeMeters(PlanetSurfaceUniforms uniforms, float2 chartMeters,
                                                  float elevationMeters, out float3 outwardUnitOut) {
    const float3 anchorPointMeters = projectPlanetChartPointToAnchorMeters(
        uniforms.eyeMetersAndRadius.w, chartMeters, elevationMeters, outwardUnitOut);
    return anchorPointMeters - uniforms.eyeMetersAndRadius.xyz;
}

TerrainDepthOnlyVertexOutput buildTerrainDepthOnlyVertexOutput(PlanetSurfaceUniforms uniforms, float2 chartMeters,
                                                               float elevationMeters) {
    float3 unusedOutwardUnit;
    const float3 eyeRelativePointMeters =
        projectPlanetChartPointToEyeRelativeMeters(uniforms, chartMeters, elevationMeters, unusedOutwardUnit);
    TerrainDepthOnlyVertexOutput output;
    output.clipPosition = mul(uniforms.viewProjection, float4(eyeRelativePointMeters, 1.0));
    return output;
}

// Decomposes a discrete 4-bit surface matter class (0..12) into continuous partition-of-unity surface weights.
void accumulateSurfaceMatterClassWeights(uint matterClass, float weight, inout float4 primarySurfaceWeights,
                                         inout float4 cryosphereAndSandWeights,
                                         inout float4 bedrockLithologyWeights) {
    if (weight <= 0.0) {
        return;
    }
    if (matterClass == surfaceMatterClassIgneousGranite) {
        primarySurfaceWeights.x += weight;
        bedrockLithologyWeights.x += weight;
    } else if (matterClass == surfaceMatterClassSandstoneSedimentary || matterClass == surfaceMatterClassShaleFine) {
        primarySurfaceWeights.x += weight;
        bedrockLithologyWeights.y += weight;
    } else if (matterClass == surfaceMatterClassMaficCrystalline) {
        primarySurfaceWeights.x += weight;
        bedrockLithologyWeights.z += weight;
    } else if (matterClass == surfaceMatterClassCarbonateLimestone) {
        primarySurfaceWeights.x += weight;
        bedrockLithologyWeights.w += weight;
    } else if (matterClass == surfaceMatterClassEvaporiteSalt) {
        primarySurfaceWeights.x += weight;
        cryosphereAndSandWeights.w += weight;
    } else if (matterClass == surfaceMatterClassTalusScree) {
        primarySurfaceWeights.y += weight;
    } else if (matterClass == surfaceMatterClassSoilClayLoam) {
        primarySurfaceWeights.z += weight;
    } else if (matterClass == surfaceMatterClassSandAeolian) {
        cryosphereAndSandWeights.z += weight;
    } else if (matterClass == surfaceMatterClassOrganicTurfMoss) {
        primarySurfaceWeights.w += weight;
    } else if (matterClass == surfaceMatterClassSnowFirn) {
        cryosphereAndSandWeights.x += weight;
    } else if (matterClass == surfaceMatterClassGlacialBlueIce) {
        cryosphereAndSandWeights.y += weight;
    } else {
        primarySurfaceWeights.x += weight;
        bedrockLithologyWeights.z += weight;
    }
}
