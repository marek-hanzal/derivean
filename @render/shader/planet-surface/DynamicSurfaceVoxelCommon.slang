#pragma once

#include "world/OctahedralNormalEncoding.slang"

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
    float4 localPositionAndPackedOctahedralNormal
) {
    DynamicSurfaceVoxelEvaluatedVertex result;
    result.localObjectPositionMeters = localPositionAndPackedOctahedralNormal.xyz * centerAndDiameterMeters.w;
    const float3 rotatedVertexMeters =
        rotateVectorByUnitQuaternion(orientationQuaternion, result.localObjectPositionMeters);
    const float3 localUnitNormal =
        unpackOctahedralNormalSnorm16x2(asuint(localPositionAndPackedOctahedralNormal.w));
    result.rotatedNormalUnit =
        normalize(rotateVectorByUnitQuaternion(orientationQuaternion, localUnitNormal));
    result.eyeRelativePositionMeters = centerAndDiameterMeters.xyz + rotatedVertexMeters;
    result.matteAlbedo = max(albedoAndTemperature.xyz, float3(0.0, 0.0, 0.0));
    result.temperatureKelvin = albedoAndTemperature.w;
    result.materialSeed = asuint(seedAndReserved.x) & 0x1FFFFFFFu;
    return result;
}
