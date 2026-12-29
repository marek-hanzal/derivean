// Shared vertex-to-fragment payload, octahedral chart-normal decoder (Cigolle et al. 2014), continuous
// per-vertex 13-class volumetric matter weight decomposition, deterministic molten-crust heave, and
// cancellation-free gnomonic projection shared bit-for-bit across VolumetricTerrain, CdlodTerrain, and DepthOnly.
#pragma once

#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "planet-surface/SurfaceAttributeUnpacking.slang"

struct VolumetricTerrainBatchUniforms {
    uint baseVertexOffset;
    uint reservedZero;
    uint reservedOne;
    uint reservedTwo;
};

struct TerrainDepthOnlyVertexOutput {
    precise float4 clipPosition : SV_Position;
};

struct VolumetricTerrainVertexOutput {
    precise float4 clipPosition : SV_Position;
    float3 worldCurvedNormal : TEXCOORD0;
    float3 materialCoordinatesMeters : TEXCOORD1;
    float3 surfaceOffsetFromEyeMeters : TEXCOORD2;
    // xyz: authoritative per-vertex mineralogy linear RGB albedo, w: baked 3D volumetric ambient occlusion [0..1].
    float4 linearAlbedoAndBakedOcclusion : TEXCOORD3;
    // x: bedrockWeight, y: talusWeight, z: soilClayWeight, w: vegetationTurfWeight.
    float4 primarySurfaceWeights : TEXCOORD4;
    // x: snowFirnWeight, y: glacialBlueIceWeight, z: sandAeolianWeight, w: evaporiteAndMoltenWeight.
    float4 cryosphereAndSandWeights : TEXCOORD5;
    // x: graniteIgneousWeight, y: sandstoneShaleWeight, z: basaltMaficWeight, w: carbonateLimestoneWeight.
    float4 bedrockLithologyWeights : TEXCOORD6;
    // x: roughness [0.08..0.98], y: wetness [0..1], z: stratigraphicBandPhase [0..1], w: surfaceTemperatureKelvin.
    float4 opticalStrataAndTemperature : TEXCOORD7;
    // x: authoritativeMoltenPlateFlag [0..1], y: waterContactProximity [0..1] (0..6 m above local liquid water),
    // z: warped 3D stratigraphicHeightOffsetMeters (0.0 for legacy archetypes), w: fractureProximity [0..1].
    float4 moltenCrustParameters : TEXCOORD8;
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

// Deterministic convective vertical heave and rocking on molten silicate crust tiles, evaluated bit-for-bit identically
// across Band A (VolumetricTerrain), Band B (CdlodTerrain), shadow cascades, depth prepass, and Pass-1 shading.
float evaluateMoltenCrustVerticalHeaveMeters(PlanetSurfaceUniforms uniforms, float2 chartMeters,
                                             float observerDistanceMeters, float packedTemperatureWord,
                                             out float slopeEastOut, out float slopeSouthOut) {
    slopeEastOut = 0.0;
    slopeSouthOut = 0.0;
    const float liveElapsedSeconds = max(uniforms.solarIrradianceAndLightingOptions.y, 0.0);
    if (liveElapsedSeconds <= 0.0) {
        return 0.0;
    }
    const float moltenPlateFlag = unpackSurfaceMagmaMoltenPlateFlag(packedTemperatureWord);
    if (moltenPlateFlag <= 0.5) {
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

void applyMoltenCrustVerticalHeave(PlanetSurfaceUniforms uniforms, float2 chartMeters, float observerDistanceMeters,
                                   float packedTemperatureWord, inout float elevationMetersInOut,
                                   inout float3 unitNormalChartInOut) {
    float slopeEast = 0.0;
    float slopeSouth = 0.0;
    const float heaveMeters = evaluateMoltenCrustVerticalHeaveMeters(
        uniforms, chartMeters, observerDistanceMeters, packedTemperatureWord, slopeEast, slopeSouth);
    if (heaveMeters != 0.0 || slopeEast != 0.0 || slopeSouth != 0.0) {
        elevationMetersInOut += heaveMeters;
        unitNormalChartInOut = normalize(unitNormalChartInOut + float3(-slopeEast, 0.0, -slopeSouth));
    }
}

// Cancellation-free gnomonic projection shared bit-for-bit across depth-only and full shading vertex shaders so
// reversed-Z camera depth prepass and Pass-1 COMPAREOP_EQUAL never diverge on Metal or DXIL.
float3 projectPlanetChartPointToEyeRelativeMeters(PlanetSurfaceUniforms uniforms, float2 chartMeters,
                                                  float elevationMeters, out float3 outwardUnitOut) {
    const float planetRadiusMeters = max(uniforms.eyeMetersAndRadius.w, 1.0);
    const float2 scaledChart = chartMeters / planetRadiusMeters;
    const float squaredOffset = dot(scaledChart, scaledChart);
    const float lengthFactor = sqrt(1.0 + squaredOffset);
    const float inverseLengthFactor = 1.0 / lengthFactor;
    const float radialDropFactor = squaredOffset * inverseLengthFactor / (1.0 + lengthFactor);
    outwardUnitOut = float3(scaledChart.x, 1.0, scaledChart.y) * inverseLengthFactor;
    return float3(
        (chartMeters.x + scaledChart.x * elevationMeters) * inverseLengthFactor - uniforms.eyeMetersAndRadius.x,
        (elevationMeters - uniforms.eyeMetersAndRadius.y) - (planetRadiusMeters + elevationMeters) * radialDropFactor,
        (chartMeters.y + scaledChart.y * elevationMeters) * inverseLengthFactor - uniforms.eyeMetersAndRadius.z);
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

// Decomposes a discrete 4-bit volumetric matter class (0..12) into continuous partition-of-unity surface weights so
// adjacent vertices (e.g. snow rim over granite overhang or clay crack over shale) interpolate smoothly with zero seams.
void accumulateVolumetricMatterClassWeights(uint matterClass, float weight, inout float4 primarySurfaceWeights,
                                            inout float4 cryosphereAndSandWeights,
                                            inout float4 bedrockLithologyWeights) {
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
    const float2 roughnessAndWetness = unpackSurfaceRoughnessAndWetness(packedTemperatureWord);

    float3 outward;
    const float3 eyeRelativePointMeters =
        projectPlanetChartPointToEyeRelativeMeters(uniforms, chartMeters, elevationMeters, outward);
    const float3 eastTangent = normalize(float3(1.0, 0.0, 0.0) - outward * outward.x);
    const float3 southTangent = normalize(cross(eastTangent, outward));
    const float3 curvedNormalUnit = normalize(
        unitNormalChart.x * eastTangent + unitNormalChart.y * outward + unitNormalChart.z * southTangent);

    float4 primarySurfaceWeights = float4(0.0, 0.0, 0.0, 0.0);
    float4 cryosphereAndSandWeights = float4(0.0, 0.0, 0.0, 0.0);
    float4 bedrockLithologyWeights = float4(0.0, 0.0, 0.0, 0.0);
    accumulateVolumetricMatterClassWeights(primaryMatterClass, 1.0 - secondaryMatterBlend, primarySurfaceWeights,
                                           cryosphereAndSandWeights, bedrockLithologyWeights);
    accumulateVolumetricMatterClassWeights(secondaryMatterClass, secondaryMatterBlend, primarySurfaceWeights,
                                           cryosphereAndSandWeights, bedrockLithologyWeights);

    VolumetricTerrainVertexOutput output;
    output.clipPosition = mul(uniforms.viewProjection, float4(eyeRelativePointMeters, 1.0));
    output.worldCurvedNormal = curvedNormalUnit;
    output.materialCoordinatesMeters = float3(chartMeters.x, elevationMeters, chartMeters.y);
    output.surfaceOffsetFromEyeMeters = eyeRelativePointMeters;
    output.linearAlbedoAndBakedOcclusion = float4(linearAlbedoRgb, bakedVolumetricOcclusion);
    output.primarySurfaceWeights = primarySurfaceWeights;
    output.cryosphereAndSandWeights = cryosphereAndSandWeights;
    output.bedrockLithologyWeights = bedrockLithologyWeights;
    output.opticalStrataAndTemperature =
        float4(roughnessAndWetness.x, roughnessAndWetness.y, stratigraphicBandPhase, surfaceTemperatureKelvin);
    output.moltenCrustParameters = float4(authoritativeMoltenPlateFlag, waterContactProximity,
                                          stratigraphicHeightOffsetMeters, saturate(fractureProximity));
    return output;
}
