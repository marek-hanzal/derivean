#include "voxel-render/VoxelPassVaryings.slang"
#include "voxel-render/ShadeVoxel.slang"

[[vk::binding(0, 2)]] Sampler2D voxelMaterial : register(t0, space2) : register(s0, space2);

float4 sampleVoxel(uint faceAndMaterial, float3 towardEye, float3 position) {
    const uint texel = (faceAndMaterial >> 3) * 2;
    const uint textureWidth = uint(voxelLighting.exposureAndTextureSize.y);
    const float2 inverseTextureSize = float2(1.0 / textureWidth, voxelLighting.exposureAndTextureSize.z);
    const float2 texelCenter = float2(texel % textureWidth, texel / textureWidth) + 0.5;
    const float4 diffuseAndRoughness = voxelMaterial.SampleLevel(texelCenter * inverseTextureSize, 0);
    const float4 emissionAndGloss = voxelMaterial.SampleLevel((texelCenter + float2(1, 0)) * inverseTextureSize, 0);
    return shadeVoxel(diffuseAndRoughness, emissionAndGloss, voxelFaceNormal(faceAndMaterial & 7),
                      towardEye, position);
}

// Flight metadata grows backward from the atlas end, starting with one word per slot.
float sampleVoxelMetadata(uint slot) {
    const uint width = uint(voxelLighting.exposureAndTextureSize.y);
    const uint texel = slot / 4;
    const float2 inverseSize = float2(1.0 / width, voxelLighting.exposureAndTextureSize.z);
    const float2 center = 1 - (float2(texel % width, texel / width) + 0.5) * inverseSize;
    return voxelMaterial.SampleLevel(center, 0)[3 - (slot % 4)];
}

bool ownsVoxelInterface(uint slot, uint ordinal) {
    const float owner = sampleVoxelMetadata(slot);
    if (owner >= 0) {
        return owner == float(ordinal + 1);
    }
    // A sparse entry stores length followed by ordered zero-based point ordinals.
    const uint start = uint(-owner);
    uint lower = start;
    uint upper = start + uint(sampleVoxelMetadata(start - 1));
    while (lower < upper) {
        const uint middle = (lower + upper) >> 1;
        const uint candidate = uint(sampleVoxelMetadata(middle));
        if (candidate == ordinal) {
            return true;
        }
        if (candidate < ordinal) {
            lower = middle + 1;
        } else {
            upper = middle;
        }
    }
    return false;
}
