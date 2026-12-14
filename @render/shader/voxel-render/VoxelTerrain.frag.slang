#include "voxel-render/VoxelPassVaryings.slang"
#include "voxel-render/ShadeVoxel.slang"

[[vk::binding(0, 2)]] Sampler2D voxelMaterial : register(t0, space2) : register(s0, space2);

[shader("fragment")]
float4 fragmentMain(VoxelPassVaryings input) : SV_Target {
    const uint texel = (input.faceAndMaterial >> 3) * 2;
    const uint textureWidth = uint(voxelLighting.exposureAndTextureSize.y);
    const float2 inverseTextureSize = float2(1.0 / textureWidth, voxelLighting.exposureAndTextureSize.z);
    const float2 texelCenter = float2(texel % textureWidth, texel / textureWidth) + 0.5;
    const float4 diffuseAndRoughness = voxelMaterial.SampleLevel(texelCenter * inverseTextureSize, 0);
    const float4 emissionAndGloss = voxelMaterial.SampleLevel((texelCenter + float2(1, 0)) * inverseTextureSize, 0);
    return shadeVoxel(diffuseAndRoughness, emissionAndGloss, voxelFaceNormal(input.faceAndMaterial & 7),
                      voxelLighting.towardCamera.xyz);
}
