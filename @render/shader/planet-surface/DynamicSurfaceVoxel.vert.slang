#include "planet-surface/DynamicSurfaceVoxelCommon.slang"
#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "world/PhysicalBlackbodyCommon.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b0, space1);
ConstantBuffer<DynamicSurfaceVoxelBatchUniforms> batchUniforms : register(b1, space1);
ByteAddressBuffer dynamicVoxels : register(t0, space0);
ByteAddressBuffer boulderVertices : register(t1, space0);
#else
ConstantBuffer<PlanetSurfaceUniforms> uniforms;
ConstantBuffer<DynamicSurfaceVoxelBatchUniforms> batchUniforms;
StructuredBuffer<float4> dynamicVoxels;
StructuredBuffer<float4> boulderVertices;
#endif

float4 loadDynamicVoxelWord(uint wordIndex) {
#ifdef DERIVEAN_DXIL
    return dynamicVoxels.Load<float4>(wordIndex * 16u);
#else
    return dynamicVoxels[wordIndex];
#endif
}

float4 loadBoulderVertexWord(uint wordIndex) {
#ifdef DERIVEAN_DXIL
    return boulderVertices.Load<float4>(wordIndex * 16u);
#else
    return boulderVertices[wordIndex];
#endif
}

float3 rotateByUnitQuaternion(float4 quaternion, float3 vectorValue) {
    const float3 imaginary = quaternion.xyz;
    const float3 crossPart = 2.0 * cross(imaginary, vectorValue);
    return vectorValue + quaternion.w * crossPart + cross(imaginary, crossPart);
}

[shader("vertex")]
DynamicSurfaceVoxelVertexOutput vertexMain(uint vertexIdentifier : SV_VertexID, uint instanceIdentifier : SV_InstanceID) {
    const uint instanceIndex = batchUniforms.firstInstanceOffset + instanceIdentifier;
    const uint recordBase = 4u * instanceIndex;
    const float4 centerAndDiameterMeters = loadDynamicVoxelWord(recordBase);
    const float4 orientationQuaternion = loadDynamicVoxelWord(recordBase + 1u);
    const float4 albedoAndTemperature = loadDynamicVoxelWord(recordBase + 2u);
    const float4 seedAndReserved = loadDynamicVoxelWord(recordBase + 3u);

    const uint vertexWordBase = 2u * vertexIdentifier;
    const float4 localPositionAndTextureCoordinateU = loadBoulderVertexWord(vertexWordBase);
    const float4 localUnitNormalAndTextureCoordinateV = loadBoulderVertexWord(vertexWordBase + 1u);

    const float3 localObjectPositionMeters = localPositionAndTextureCoordinateU.xyz * centerAndDiameterMeters.w;
    const float3 rotatedVertexMeters = rotateByUnitQuaternion(orientationQuaternion, localObjectPositionMeters);
    const float3 rotatedNormalUnit =
        normalize(rotateByUnitQuaternion(orientationQuaternion, localUnitNormalAndTextureCoordinateV.xyz));
    const float3 eyeRelativePositionMeters = centerAndDiameterMeters.xyz + rotatedVertexMeters;
    const float3 chartPointMeters = eyeRelativePositionMeters + uniforms.eyeMetersAndRadius.xyz;
    const float planetRadiusMeters = max(uniforms.eyeMetersAndRadius.w, 1.0);

    DynamicSurfaceVoxelVertexOutput output;
    output.clipPosition = mul(uniforms.viewProjection, float4(eyeRelativePositionMeters, 1.0));
    output.surfaceNormal = rotatedNormalUnit;
    output.surfaceOffsetFromEyeMeters = eyeRelativePositionMeters;
    output.planetCenteredPosition = chartPointMeters / planetRadiusMeters + float3(0.0, 1.0, 0.0);
    output.matteAlbedo = max(albedoAndTemperature.xyz, float3(0.0, 0.0, 0.0));
    output.emissionRadianceAndTemperature = float4(
        computePhysicalBlackbodyLinearColor(albedoAndTemperature.w) * referenceSilicateThermalEmissivity,
        albedoAndTemperature.w);
    output.localObjectPositionMeters = localObjectPositionMeters;
    output.materialSeed = asuint(seedAndReserved.x) & 0x1FFFFFFFu;
    return output;
}
