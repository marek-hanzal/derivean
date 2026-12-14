#include "voxel-render/VoxelPassVaryings.slang"
#include "voxel-render/ShadeVoxel.slang"

[[vk::binding(0, 2)]] Sampler2D voxelMaterial : register(t0, space2) : register(s0, space2);

float4 sampleVoxel(uint faceAndMaterial, float3 towardEye) {
    const uint texel = (faceAndMaterial >> 3) * 2;
    const uint textureWidth = uint(voxelLighting.exposureAndTextureSize.y);
    const float2 inverseTextureSize = float2(1.0 / textureWidth, voxelLighting.exposureAndTextureSize.z);
    const float2 texelCenter = float2(texel % textureWidth, texel / textureWidth) + 0.5;
    const float4 diffuseAndRoughness = voxelMaterial.SampleLevel(texelCenter * inverseTextureSize, 0);
    const float4 emissionAndGloss = voxelMaterial.SampleLevel((texelCenter + float2(1, 0)) * inverseTextureSize, 0);
    return shadeVoxel(diffuseAndRoughness, emissionAndGloss, voxelFaceNormal(faceAndMaterial & 7),
                      towardEye);
}

// Flight owners are one word per slot, in reverse order from the atlas end.
float sampleVoxelOwner(uint slot) {
    const uint width = uint(voxelLighting.exposureAndTextureSize.y);
    const uint texel = slot / 4;
    const float2 inverseSize = float2(1.0 / width, voxelLighting.exposureAndTextureSize.z);
    const float2 center = 1 - (float2(texel % width, texel / width) + 0.5) * inverseSize;
    return voxelMaterial.SampleLevel(center, 0)[3 - (slot % 4)];
}
