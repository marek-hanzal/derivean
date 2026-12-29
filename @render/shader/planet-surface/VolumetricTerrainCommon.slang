// Shared vertex-to-fragment payload, octahedral chart-normal decoder (Cigolle et al. 2014), continuous
// per-vertex 13-class volumetric matter weight decomposition, and cancellation-free gnomonic projection shared
// bit-for-bit across VolumetricTerrain.vert.slang and CdlodTerrain.vert.slang.
#pragma once

#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "planet-surface/SurfaceAttributeUnpacking.slang"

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
    // x: authoritativeMoltenPlateFlag [0..1], y: moltenSilicateCrustWeight [0..1],
    // z: warped 3D stratigraphicHeightOffsetMeters (0.0 for legacy archetypes), w: fractureProximity [0..1].
    float4 moltenCrustParameters : TEXCOORD9;
    // Linear capillary proximity [0..1] over 0..6 m above local liquid water surface (0 = dry / no nearby water).
    float waterContactProximity : TEXCOORD10;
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

// Cancellation-free planetary chart curvature projection, orthonormal tangent-frame normal rotation, and
// VolumetricTerrainVertexOutput packing shared bit-for-bit across VolumetricTerrain.vert.slang and
// CdlodTerrain.vert.slang so both representations preserve identical Early-Z invariance and fragment shading.
VolumetricTerrainVertexOutput buildVolumetricTerrainVertexOutput(
    PlanetSurfaceUniforms uniforms, float2 chartMeters, float elevationMeters, float3 unitNormalChart,
    uint materialBits, float packedTemperatureWord, float packedAlbedoWord, float stratigraphicHeightOffsetMeters,
    float fractureProximity) {
    const float bakedVolumetricOcclusion = float(materialBits & 255u) * (1.0 / 255.0);
    const uint primaryMatterClass = (materialBits >> 8u) & 15u;
    const uint secondaryMatterClass = (materialBits >> 12u) & 15u;
    const float secondaryMatterBlend = float((materialBits >> 16u) & 15u) * (1.0 / 15.0);
    const float stratigraphicBandPhase = float((materialBits >> 20u) & 15u) * (1.0 / 15.0);
    const float waterContactProximity = float((materialBits >> 24u) & 15u) * (1.0 / 15.0);

    const float surfaceTemperatureKelvin = unpackSurfaceTemperatureKelvin(packedTemperatureWord);
    const float authoritativeMoltenPlateFlag = unpackSurfaceMagmaMoltenPlateFlag(packedTemperatureWord);
    const float3 linearAlbedoRgb = unpackSurfaceMatteAlbedo(packedAlbedoWord);
    const float4 opticalChannels = unpackSurfaceOpticalChannels(packedTemperatureWord, packedAlbedoWord);

    const float planetRadiusMeters = max(uniforms.eyeMetersAndRadius.w, 1.0);
    const float2 scaledChart = chartMeters / planetRadiusMeters;
    const float squaredOffset = dot(scaledChart, scaledChart);
    const float lengthFactor = sqrt(1.0 + squaredOffset);
    const float inverseLengthFactor = 1.0 / lengthFactor;
    const float radialDropFactor = squaredOffset * inverseLengthFactor / (1.0 + lengthFactor);
    const float3 outward = float3(scaledChart.x, 1.0, scaledChart.y) * inverseLengthFactor;
    const float3 eyeRelativePointMeters = float3(
        (chartMeters.x + scaledChart.x * elevationMeters) * inverseLengthFactor - uniforms.eyeMetersAndRadius.x,
        (elevationMeters - uniforms.eyeMetersAndRadius.y) - (planetRadiusMeters + elevationMeters) * radialDropFactor,
        (chartMeters.y + scaledChart.y * elevationMeters) * inverseLengthFactor - uniforms.eyeMetersAndRadius.z);
    const float3 projectedPointMeters = eyeRelativePointMeters + uniforms.eyeMetersAndRadius.xyz;
    const float3 eastTangent = normalize(float3(1.0, 0.0, 0.0) - outward * outward.x);
    const float3 southTangent = normalize(cross(eastTangent, outward));
    const float3 curvedNormalUnit = normalize(
        unitNormalChart.x * eastTangent + unitNormalChart.y * outward + unitNormalChart.z * southTangent);

    float4 primarySurfaceWeights = float4(0.0, 0.0, 0.0, 0.0);
    float4 cryosphereAndSandWeights = float4(0.0, 0.0, 0.0, 0.0);
    float4 bedrockLithologyWeights = float4(0.0, 0.0, 0.0, 0.0);
    float moltenCrustWeight = 0.0;
    accumulateVolumetricMatterClassWeights(primaryMatterClass, 1.0 - secondaryMatterBlend, primarySurfaceWeights,
                                           cryosphereAndSandWeights, bedrockLithologyWeights, moltenCrustWeight);
    accumulateVolumetricMatterClassWeights(secondaryMatterClass, secondaryMatterBlend, primarySurfaceWeights,
                                           cryosphereAndSandWeights, bedrockLithologyWeights, moltenCrustWeight);

    VolumetricTerrainVertexOutput output;
    output.clipPosition = mul(uniforms.viewProjection, float4(eyeRelativePointMeters, 1.0));
    output.worldCurvedNormal = curvedNormalUnit;
    output.materialCoordinatesMeters = float3(chartMeters.x, elevationMeters, chartMeters.y);
    output.surfaceOffsetFromEyeMeters = eyeRelativePointMeters;
    output.planetCenteredPosition = projectedPointMeters / planetRadiusMeters + float3(0.0, 1.0, 0.0);
    output.linearAlbedoAndBakedOcclusion = float4(linearAlbedoRgb, bakedVolumetricOcclusion);
    output.primarySurfaceWeights = primarySurfaceWeights;
    output.cryosphereAndSandWeights = cryosphereAndSandWeights;
    output.bedrockLithologyWeights = bedrockLithologyWeights;
    output.opticalStrataAndTemperature =
        float4(opticalChannels.x, opticalChannels.y, stratigraphicBandPhase, surfaceTemperatureKelvin);
    output.moltenCrustParameters = float4(authoritativeMoltenPlateFlag, moltenCrustWeight,
                                          stratigraphicHeightOffsetMeters, saturate(fractureProximity));
    output.waterContactProximity = waterContactProximity;
    return output;
}
