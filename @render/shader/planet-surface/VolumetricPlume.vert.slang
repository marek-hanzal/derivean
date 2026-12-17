#include "planet-surface/VolumetricPlumeCommon.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<VolumetricPlumeFrameUniforms> uniforms : register(b0, space1);
ConstantBuffer<VolumetricPlumeInstanceBlock> plumeInstances : register(b1, space1);
#else
ConstantBuffer<VolumetricPlumeFrameUniforms> uniforms;
ConstantBuffer<VolumetricPlumeInstanceBlock> plumeInstances;
#endif

float4 loadVolumetricPlumeWord(uint wordIndex) {
    return plumeInstances.words[min(wordIndex, 111u)];
}

static const float3 plumeBoxFaceNormals[6] = {
    float3(1.0, 0.0, 0.0),
    float3(-1.0, 0.0, 0.0),
    float3(0.0, 1.0, 0.0),
    float3(0.0, -1.0, 0.0),
    float3(0.0, 0.0, 1.0),
    float3(0.0, 0.0, -1.0),
};

static const float3 plumeBoxTangentsHorizontal[6] = {
    float3(0.0, 1.0, 0.0),
    float3(0.0, 0.0, 1.0),
    float3(0.0, 0.0, 1.0),
    float3(1.0, 0.0, 0.0),
    float3(1.0, 0.0, 0.0),
    float3(0.0, 1.0, 0.0),
};

static const float3 plumeBoxTangentsVertical[6] = {
    float3(0.0, 0.0, 1.0),
    float3(0.0, 1.0, 0.0),
    float3(1.0, 0.0, 0.0),
    float3(0.0, 0.0, 1.0),
    float3(0.0, 1.0, 0.0),
    float3(1.0, 0.0, 0.0),
};

static const float2 plumeFaceQuadCorners[6] = {
    float2(-1.0, -1.0),
    float2(1.0, -1.0),
    float2(1.0, 1.0),
    float2(-1.0, -1.0),
    float2(1.0, 1.0),
    float2(-1.0, 1.0),
};

// Projects the 3D world-aligned bounding volume of each active plume (front faces culled so camera-inside works cleanly).
[shader("vertex")]
VolumetricPlumeVertexOutput vertexMain(uint vertexIdentifier : SV_VertexID, uint instanceIdentifier : SV_InstanceID) {
    const uint recordBase = 7u * instanceIdentifier;
    const float4 centerAndRadius = loadVolumetricPlumeWord(recordBase);
    const float4 localEastAndHeight = loadVolumetricPlumeWord(recordBase + 1u);
    const float4 localUpAndAge = loadVolumetricPlumeWord(recordBase + 2u);
    const float4 localSouthAndLifetime = loadVolumetricPlumeWord(recordBase + 3u);
    const float4 thermalGravityAndAtmosphere = loadVolumetricPlumeWord(recordBase + 4u);
    const float4 dustAlbedoAndDensityScale = loadVolumetricPlumeWord(recordBase + 5u);
    const float4 kindSeedAndReserved = loadVolumetricPlumeWord(recordBase + 6u);

    const uint plumeKind = asuint(kindSeedAndReserved.x);
    const uint randomSeed = asuint(kindSeedAndReserved.y);

    float3 boxMinimumMeters = float3(0.0, 0.0, 0.0);
    float3 boxMaximumMeters = float3(0.0, 0.0, 0.0);
    computeVolumetricPlumeLocalBoxBounds(plumeKind, centerAndRadius.w, localEastAndHeight.w, localUpAndAge.w,
                                         localSouthAndLifetime.w, boxMinimumMeters, boxMaximumMeters);

    const uint faceIndex = min(vertexIdentifier / 6u, 5u);
    const uint cornerIndex = vertexIdentifier % 6u;
    const float2 corner = plumeFaceQuadCorners[cornerIndex];
    const float3 unitCorner = plumeBoxFaceNormals[faceIndex] + corner.x * plumeBoxTangentsHorizontal[faceIndex] +
                              corner.y * plumeBoxTangentsVertical[faceIndex];
    const float3 localPointMeters = lerp(boxMinimumMeters, boxMaximumMeters, unitCorner * 0.5 + 0.5);

    const float3 eyeRelativeVertexMeters =
        centerAndRadius.xyz + localEastAndHeight.xyz * localPointMeters.x + localUpAndAge.xyz * localPointMeters.y +
        localSouthAndLifetime.xyz * localPointMeters.z;

    VolumetricPlumeVertexOutput output;
    output.clipPosition = mul(uniforms.viewProjection, float4(eyeRelativeVertexMeters, 1.0));
    output.eyeRelativePositionMeters = eyeRelativeVertexMeters;
    output.centerAndRadiusMeters = centerAndRadius;
    output.localEastAndHeightMeters = localEastAndHeight;
    output.localUpAndAgeSeconds = localUpAndAge;
    output.localSouthAndLifetimeSeconds = localSouthAndLifetime;
    output.thermalGravityAndAtmosphere = thermalGravityAndAtmosphere;
    output.dustAlbedoAndDensityScale = dustAlbedoAndDensityScale;
    output.kindAndSeed = uint2(plumeKind, randomSeed);
    return output;
}
