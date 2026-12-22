#include "planet-surface/DynamicSurfaceVoxelCommon.slang"
#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "world/PhysicalBlackbodyCommon.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b0, space1);
ByteAddressBuffer dynamicVoxels : register(t0, space0);
#else
ConstantBuffer<PlanetSurfaceUniforms> uniforms;
StructuredBuffer<float4> dynamicVoxels;
#endif

float4 loadDynamicVoxelWord(uint wordIndex) {
#ifdef DERIVEAN_DXIL
    return dynamicVoxels.Load<float4>(wordIndex * 16u);
#else
    return dynamicVoxels[wordIndex];
#endif
}

float3 rotateByUnitQuaternion(float4 quaternion, float3 vectorValue) {
    const float3 imaginary = quaternion.xyz;
    const float3 crossPart = 2.0 * cross(imaginary, vectorValue);
    return vectorValue + quaternion.w * crossPart + cross(imaginary, crossPart);
}

static const float3 kCubeFaceNormals[6] = {
    float3(1.0, 0.0, 0.0),
    float3(-1.0, 0.0, 0.0),
    float3(0.0, 1.0, 0.0),
    float3(0.0, -1.0, 0.0),
    float3(0.0, 0.0, 1.0),
    float3(0.0, 0.0, -1.0),
};

static const float3 kCubeFaceTangentsU[6] = {
    float3(0.0, 1.0, 0.0),
    float3(0.0, 0.0, 1.0),
    float3(0.0, 0.0, 1.0),
    float3(1.0, 0.0, 0.0),
    float3(1.0, 0.0, 0.0),
    float3(0.0, 1.0, 0.0),
};

static const float3 kCubeFaceTangentsV[6] = {
    float3(0.0, 0.0, 1.0),
    float3(0.0, 1.0, 0.0),
    float3(1.0, 0.0, 0.0),
    float3(0.0, 0.0, 1.0),
    float3(0.0, 1.0, 0.0),
    float3(1.0, 0.0, 0.0),
};

static const float2 kFaceQuadCorners[6] = {
    float2(-1.0, -1.0),
    float2(1.0, -1.0),
    float2(1.0, 1.0),
    float2(-1.0, -1.0),
    float2(1.0, 1.0),
    float2(-1.0, 1.0),
};

[shader("vertex")]
DynamicSurfaceVoxelVertexOutput vertexMain(uint vertexIdentifier : SV_VertexID, uint instanceIdentifier : SV_InstanceID) {
    const uint recordBase = 4u * instanceIdentifier;
    const float4 centerAndHalfEdge = loadDynamicVoxelWord(recordBase);
    const float4 orientationQuaternion = loadDynamicVoxelWord(recordBase + 1u);
    const float4 albedoAndTemperature = loadDynamicVoxelWord(recordBase + 2u);
    const float4 seedAndReserved = loadDynamicVoxelWord(recordBase + 3u);

    const uint faceIndex = min(vertexIdentifier / 6u, 5u);
    const uint cornerIndex = vertexIdentifier % 6u;
    const float2 corner = kFaceQuadCorners[cornerIndex];

    const float3 localNormal = kCubeFaceNormals[faceIndex];
    const float3 localVertex =
        (localNormal + corner.x * kCubeFaceTangentsU[faceIndex] + corner.y * kCubeFaceTangentsV[faceIndex]) *
        centerAndHalfEdge.w;

    const float3 rotatedVertex = rotateByUnitQuaternion(orientationQuaternion, localVertex);
    const float3 rotatedNormal = normalize(rotateByUnitQuaternion(orientationQuaternion, localNormal));
    const float3 eyeRelativePositionMeters = centerAndHalfEdge.xyz + rotatedVertex;
    const float3 chartPointMeters = eyeRelativePositionMeters + uniforms.eyeMetersAndRadius.xyz;
    const float planetRadiusMeters = max(uniforms.eyeMetersAndRadius.w, 1.0);

    DynamicSurfaceVoxelVertexOutput output;
    output.clipPosition = mul(uniforms.viewProjection, float4(eyeRelativePositionMeters, 1.0));
    output.surfaceNormal = rotatedNormal;
    output.surfaceOffsetFromEyeMeters = eyeRelativePositionMeters;
    output.planetCenteredPosition = chartPointMeters / planetRadiusMeters + float3(0.0, 1.0, 0.0);
    output.matteAlbedoAndSeed = float4(max(albedoAndTemperature.xyz, float3(0.0, 0.0, 0.0)), seedAndReserved.x);
    output.emissionRadianceAndTemperature = float4(
        computePhysicalBlackbodyLinearColor(albedoAndTemperature.w) * referenceSilicateThermalEmissivity,
        albedoAndTemperature.w);
    output.localFaceUv = corner * 0.5 + 0.5;
    output.faceAxis = faceIndex / 2u;
    return output;
}
