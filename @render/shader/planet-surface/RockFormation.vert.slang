#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "planet-surface/SurfaceAttributeUnpacking.slang"
#include "world/PhysicalBlackbodyCommon.slang"

struct RockFormationBatchUniforms {
    float4 geologicalStructure;
    uint baseVertexOffset;
    uint reservedZero;
    uint reservedOne;
    uint reservedTwo;
};

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b0, space1);
ConstantBuffer<RockFormationBatchUniforms> batchUniforms : register(b1, space1);
ByteAddressBuffer rockFormationVertices : register(t0, space0);
#else
ConstantBuffer<PlanetSurfaceUniforms> uniforms;
ConstantBuffer<RockFormationBatchUniforms> batchUniforms;
StructuredBuffer<float4> rockFormationVertices;
#endif

float4 loadRockFormationVertexWord(uint wordIndex) {
#ifdef DERIVEAN_DXIL
    return rockFormationVertices.Load<float4>(wordIndex * 16u);
#else
    return rockFormationVertices[wordIndex];
#endif
}

// Decodes a 3D chart-space unit normal from its float32 octahedral projection (Cigolle et al. 2014; docs/credits.md).
float3 decodeOctahedralChartUnitNormal(float2 encoded) {
    float3 normal = float3(encoded.x, 1.0 - abs(encoded.x) - abs(encoded.y), encoded.y);
    if (normal.y < 0.0) {
        const float2 folded = (1.0 - abs(normal.zx)) * float2(normal.x >= 0.0 ? 1.0 : -1.0,
                                                              normal.z >= 0.0 ? 1.0 : -1.0);
        normal.x = folded.x;
        normal.z = folded.y;
    }
    return normalize(normal);
}

[shader("vertex")]
PlanetSurfaceVertexOutput vertexMain(uint vertexIdentifier : SV_VertexID) {
    const uint vertexIndex = batchUniforms.baseVertexOffset + vertexIdentifier;
    const uint wordBase = 2u * vertexIndex;
    const float4 positionAndOcclusion = loadRockFormationVertexWord(wordBase);
    const float4 normalAndAttributes = loadRockFormationVertexWord(wordBase + 1u);

    const float2 chartMeters = positionAndOcclusion.xz;
    const float elevationMeters = positionAndOcclusion.y;
    const float roofOcclusion = saturate(positionAndOcclusion.w);
    const float3 unitNormalChart = decodeOctahedralChartUnitNormal(normalAndAttributes.xy);
    const float packedTemperatureWord = normalAndAttributes.z;
    const float packedAlbedoWord = normalAndAttributes.w;

    // Single-rsqrt planetary chart projection + orthonormal tangent-frame normal rotation matching SurfaceRoofTopology.
    const float planetRadiusMeters = max(uniforms.eyeMetersAndRadius.w, 1.0);
    const float2 scaledChart = chartMeters / planetRadiusMeters;
    const float squaredOffset = dot(scaledChart, scaledChart);
    const float lengthFactor = sqrt(1.0 + squaredOffset);
    const float inverseLengthFactor = 1.0 / lengthFactor;
    const float3 outward = float3(scaledChart.x, 1.0, scaledChart.y) * inverseLengthFactor;
    const float3 surfaceChartPointMeters = float3(
        chartMeters.x * inverseLengthFactor,
        -planetRadiusMeters * squaredOffset * inverseLengthFactor / (1.0 + lengthFactor),
        chartMeters.y * inverseLengthFactor);
    const float3 projectedPointMeters = surfaceChartPointMeters + outward * elevationMeters;
    const float3 eastTangent = normalize(float3(1.0, 0.0, 0.0) - outward * outward.x);
    const float3 southTangent = cross(eastTangent, outward);
    const float3 curvedNormalUnit =
        unitNormalChart.x * eastTangent + unitNormalChart.y * outward + unitNormalChart.z * southTangent;

    const float surfaceTemperatureKelvin = unpackSurfaceTemperatureKelvin(packedTemperatureWord);
    const float3 emissionRadiance = surfaceTemperatureKelvin > kBlackbodyVisibilityStartKelvin
        ? (computePhysicalBlackbodyLinearColor(surfaceTemperatureKelvin) * referenceSilicateThermalEmissivity)
        : float3(0.0, 0.0, 0.0);

    PlanetSurfaceVertexOutput output;
    output.clipPosition =
        mul(uniforms.viewProjection, float4(projectedPointMeters - uniforms.eyeMetersAndRadius.xyz, 1.0));
    output.radialNormal = curvedNormalUnit;
    output.surfaceOffsetFromEyeMeters = projectedPointMeters - uniforms.eyeMetersAndRadius.xyz;
    output.planetCenteredPosition = projectedPointMeters / planetRadiusMeters + float3(0.0, 1.0, 0.0);
    output.materialCoordinatesMeters = float3(chartMeters.x, elevationMeters, chartMeters.y);
    output.matteAlbedoAndOcclusion = float4(unpackSurfaceMatteAlbedo(packedAlbedoWord), roofOcclusion);
    output.liquidWaterAndGrainScale = float2(0.0, unpackSurfaceMineralGrainScale(packedTemperatureWord));
    output.surfaceOpticalChannels = unpackSurfaceOpticalChannels(packedTemperatureWord, packedAlbedoWord);
    output.geologicalStructure = batchUniforms.geologicalStructure;
    output.surfaceLayerCoverAndCurvature = float4(0.0, 0.0, 0.0, 0.0);
    output.chunkLayerRegimesAndIce = unpackGeologicalLayerRegimesAndIce(batchUniforms.geologicalStructure);
    output.emissionRadianceAndTemperature = float4(emissionRadiance, surfaceTemperatureKelvin);
    return output;
}
