#pragma once

struct DynamicSurfaceVoxelBatchUniforms {
    uint firstInstanceOffset;
    uint reservedZero;
    uint reservedOne;
    uint reservedTwo;
};

struct DynamicSurfaceVoxelVertexOutput {
    precise float4 clipPosition : SV_Position;
    float3 surfaceNormal : TEXCOORD0;
    float3 surfaceOffsetFromEyeMeters : TEXCOORD1;
    float3 matteAlbedo : TEXCOORD2;
    float4 emissionRadianceAndTemperature : TEXCOORD3;
    float3 localObjectPositionMeters : TEXCOORD4;
    nointerpolation uint materialSeed : TEXCOORD5;
};

struct DynamicSurfaceVoxelEvaluatedVertex {
    float3 eyeRelativePositionMeters;
    float3 rotatedNormalUnit;
    float3 localObjectPositionMeters;
    float3 matteAlbedo;
    float temperatureKelvin;
    uint materialSeed;
};

float3 rotateVectorByUnitQuaternion(float4 quaternion, float3 vectorValue) {
    const float3 imaginary = quaternion.xyz;
    const float3 crossPart = 2.0 * cross(imaginary, vectorValue);
    return vectorValue + quaternion.w * crossPart + cross(imaginary, crossPart);
}

DynamicSurfaceVoxelEvaluatedVertex evaluateDynamicVoxelVertexTransform(
    float4 centerAndDiameterMeters, float4 orientationQuaternion, float4 albedoAndTemperature, float4 seedAndReserved,
    float4 localPositionAndTextureCoordinateU, float4 localUnitNormalAndTextureCoordinateV
) {
    DynamicSurfaceVoxelEvaluatedVertex result;
    result.localObjectPositionMeters = localPositionAndTextureCoordinateU.xyz * centerAndDiameterMeters.w;
    const float3 rotatedVertexMeters =
        rotateVectorByUnitQuaternion(orientationQuaternion, result.localObjectPositionMeters);
    result.rotatedNormalUnit =
        normalize(rotateVectorByUnitQuaternion(orientationQuaternion, localUnitNormalAndTextureCoordinateV.xyz));
    result.eyeRelativePositionMeters = centerAndDiameterMeters.xyz + rotatedVertexMeters;
    result.matteAlbedo = max(albedoAndTemperature.xyz, float3(0.0, 0.0, 0.0));
    result.temperatureKelvin = albedoAndTemperature.w;
    result.materialSeed = asuint(seedAndReserved.x) & 0x1FFFFFFFu;
    return result;
}
