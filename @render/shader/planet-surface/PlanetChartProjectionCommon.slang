// Shared planetary gnomonic chart projection, octahedral normal decoding (Cigolle et al. 2014), continuous 13-class
// surface matter weight decomposition, and deterministic molten-crust vertical heave shared bit-for-bit across Band A
// Sparse SDF, Band B/C GPU Meshlets, GPU Fluid, and Cascade Shadow Passes.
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

// Deterministic convective vertical heave and rocking on molten silicate crust surfaces.
float evaluateMoltenCrustVerticalHeaveMeters(PlanetSurfaceUniforms uniforms, float2 chartMeters,
                                             float observerDistanceMeters, float moltenPlateWeight,
                                             out float slopeEastOut, out float slopeSouthOut) {
    slopeEastOut = 0.0;
    slopeSouthOut = 0.0;
    const float liveElapsedSeconds = max(uniforms.solarIrradianceAndLightingOptions.y, 0.0);
    if (liveElapsedSeconds <= 0.0 || moltenPlateWeight <= 0.5) {
        return 0.0;
    }
    const float heaveDistanceFade = 1.0 - smoothstep(260.0, 1400.0, observerDistanceMeters);
    if (heaveDistanceFade <= 1.0e-3) {
        return 0.0;
    }
    const float2 phaseOriginMeters =
        chartMeters + float2(uniforms.surfaceGrid.xy) / max(float(uniforms.surfaceGrid.z), 1.0);
    const float wavePhaseA = phaseOriginMeters.x * 0.048 + phaseOriginMeters.y * 0.031 - liveElapsedSeconds * 0.42;
    const float wavePhaseB = phaseOriginMeters.x * -0.029 + phaseOriginMeters.y * 0.056 + liveElapsedSeconds * 0.31;
    const float wavePhaseC = phaseOriginMeters.x * 0.115 + phaseOriginMeters.y * -0.088 - liveElapsedSeconds * 0.68;
    float sineA, cosineA, sineB, cosineB, sineC, cosineC;
    sincos(wavePhaseA, sineA, cosineA);
    sincos(wavePhaseB, sineB, cosineB);
    sincos(wavePhaseC, sineC, cosineC);
    slopeEastOut = (0.24 * 0.048 * cosineA - 0.18 * 0.029 * cosineB + 0.09 * 0.115 * cosineC) * heaveDistanceFade;
    slopeSouthOut = (0.24 * 0.031 * cosineA + 0.18 * 0.056 * cosineB - 0.09 * 0.088 * cosineC) * heaveDistanceFade;
    return (0.24 * sineA + 0.18 * sineB + 0.09 * sineC) * heaveDistanceFade;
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
