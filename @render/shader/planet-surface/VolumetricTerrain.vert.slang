#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "planet-surface/SurfaceAttributeUnpacking.slang"
#include "planet-surface/VolumetricTerrainCommon.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b0, space1);
ConstantBuffer<VolumetricTerrainBatchUniforms> batchUniforms : register(b1, space1);
ByteAddressBuffer volumetricVertices : register(t0, space0);
#else
ConstantBuffer<PlanetSurfaceUniforms> uniforms;
ConstantBuffer<VolumetricTerrainBatchUniforms> batchUniforms;
StructuredBuffer<float4> volumetricVertices;
#endif

float4 loadVolumetricVertexWord(uint wordIndex) {
#ifdef DERIVEAN_DXIL
    return volumetricVertices.Load<float4>(wordIndex * 16u);
#else
    return volumetricVertices[wordIndex];
#endif
}

// Indexed vertex-pull shader for compact 32-byte (2 x float4) 3D Dual Contouring volumetric terrain bricks.
// Applies single-rsqrt spherical curvature projection, orthonormal tangent-frame normal rotation, and continuous
// per-vertex matter weight unpacking with Metal and DXIL sm_6_2 parity.
[shader("vertex")]
VolumetricTerrainVertexOutput vertexMain(uint vertexIdentifier : SV_VertexID) {
    const uint vertexIndex = batchUniforms.baseVertexOffset + vertexIdentifier;
    const uint wordBase = 2u * vertexIndex;
    const float4 positionAndPackedMaterial = loadVolumetricVertexWord(wordBase);
    const float4 octahedralNormalAndThermalAlbedo = loadVolumetricVertexWord(wordBase + 1u);

    const float2 chartMeters = positionAndPackedMaterial.xz;
    const float elevationMeters = positionAndPackedMaterial.y;
    const uint materialBits = asuint(positionAndPackedMaterial.w);
    const float bakedVolumetricOcclusion = float(materialBits & 255u) * (1.0 / 255.0);
    const uint primaryMatterClass = (materialBits >> 8u) & 15u;
    const uint secondaryMatterClass = (materialBits >> 12u) & 15u;
    const float secondaryMatterBlend = float((materialBits >> 16u) & 15u) * (1.0 / 15.0);
    const float stratigraphicBandPhase = float((materialBits >> 20u) & 15u) * (1.0 / 15.0);

    const float3 unitNormalChart = decodeOctahedralChartUnitNormal(octahedralNormalAndThermalAlbedo.xy);
    const float packedTemperatureWord = octahedralNormalAndThermalAlbedo.z;
    const float packedAlbedoWord = octahedralNormalAndThermalAlbedo.w;
    const float surfaceTemperatureKelvin = unpackSurfaceTemperatureKelvin(packedTemperatureWord);
    const float authoritativeMoltenPlateFlag = unpackSurfaceMagmaMoltenPlateFlag(packedTemperatureWord);
    const float3 linearAlbedoRgb = unpackSurfaceMatteAlbedo(packedAlbedoWord);
    const float4 opticalChannels = unpackSurfaceOpticalChannels(packedTemperatureWord, packedAlbedoWord);

    // Cancellation-free planetary chart curvature projection + orthonormal tangent-frame normal rotation.
    // Computing (elevationMeters - eyeMeters.y) before subtracting spherical drop eliminates high-altitude float32
    // cancellation and preserves exact reversed-Z Early-Z invariance between depth prepass and Pass-1 shading.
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
    output.moltenCrustParameters = float4(authoritativeMoltenPlateFlag, moltenCrustWeight, 0.0, 0.0);
    return output;
}
