// Shared vertex-to-fragment payload, octahedral chart-normal decoder (Cigolle et al. 2014), and continuous
// per-vertex 13-class volumetric matter weight decomposition for 3D volumetric terrain rendering.
#pragma once

struct VolumetricTerrainBatchUniforms {
    uint baseVertexOffset;
    uint reservedZero;
    uint reservedOne;
    uint reservedTwo;
};

struct VolumetricTerrainVertexOutput {
    float4 clipPosition : SV_Position;
    float3 worldCurvedNormal : TEXCOORD0;
    float3 materialCoordinatesMeters : TEXCOORD1;
    float3 surfaceOffsetFromEyeMeters : TEXCOORD2;
    float3 planetCenteredPosition : TEXCOORD3;
    // xyz: authoritative per-vertex mineralogy linear RGB albedo, w: baked 3D volumetric ambient occlusion [0..1].
    float4 linearAlbedoAndBakedOcclusion : TEXCOORD4;
    // x: bedrockWeight, y: talusWeight, z: soilClayWeight, w: vegetationTurfWeight.
    float4 primarySurfaceWeights : TEXCOORD5;
    // x: snowFirnWeight, y: glacialBlueIceWeight, z: sandAeolianWeight, w: evaporiteAndMoltenWeight.
    float4 cryosphereAndSandWeights : TEXCOORD6;
    // x: graniteIgneousWeight, y: sandstoneShaleWeight, z: basaltMaficWeight, w: carbonateLimestoneWeight.
    float4 bedrockLithologyWeights : TEXCOORD7;
    // x: roughness [0.08..0.98], y: wetness [0..1], z: stratigraphicBandPhase [0..1], w: surfaceTemperatureKelvin.
    float4 opticalStrataAndTemperature : TEXCOORD8;
    // x: authoritativeMoltenPlateFlag [0..1], y: moltenSilicateCrustWeight [0..1], zw: reserved.
    float4 moltenCrustParameters : TEXCOORD9;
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

// Decomposes a discrete 4-bit volumetric matter class (0..12) into continuous partition-of-unity surface weights so
// adjacent vertices (e.g. snow rim over granite overhang or clay crack over shale) interpolate smoothly with zero seams.
void accumulateVolumetricMatterClassWeights(uint matterClass, float weight, inout float4 primarySurfaceWeights,
                                            inout float4 cryosphereAndSandWeights,
                                            inout float4 bedrockLithologyWeights, inout float moltenCrustWeight) {
    if (weight <= 0.0) {
        return;
    }
    if (matterClass == 0u) {
        primarySurfaceWeights.x += weight;
        bedrockLithologyWeights.x += weight;
    } else if (matterClass == 1u || matterClass == 4u) {
        primarySurfaceWeights.x += weight;
        bedrockLithologyWeights.y += weight;
    } else if (matterClass == 2u) {
        primarySurfaceWeights.x += weight;
        bedrockLithologyWeights.z += weight;
    } else if (matterClass == 3u) {
        primarySurfaceWeights.x += weight;
        bedrockLithologyWeights.w += weight;
    } else if (matterClass == 5u) {
        primarySurfaceWeights.x += weight;
        cryosphereAndSandWeights.w += weight;
    } else if (matterClass == 6u) {
        primarySurfaceWeights.y += weight;
    } else if (matterClass == 7u) {
        primarySurfaceWeights.z += weight;
    } else if (matterClass == 8u) {
        cryosphereAndSandWeights.z += weight;
    } else if (matterClass == 9u) {
        primarySurfaceWeights.w += weight;
    } else if (matterClass == 10u) {
        cryosphereAndSandWeights.x += weight;
    } else if (matterClass == 11u) {
        cryosphereAndSandWeights.y += weight;
    } else {
        primarySurfaceWeights.x += weight;
        bedrockLithologyWeights.z += weight;
        moltenCrustWeight += weight;
    }
}
