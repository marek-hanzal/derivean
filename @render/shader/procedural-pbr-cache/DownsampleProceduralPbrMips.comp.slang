// Multi-mip variance-preserving Toksvig (2005) compute mip-chain downsampler emitting 1..3 mip levels per pass
// from an intermediate scratch buffer with zero same-texture read/write aliasing across Metal, DX12, and Vulkan.
#include "procedural-pbr-cache/ProceduralPbrCacheTypes.slang"

#ifdef DERIVEAN_DXIL
ByteAddressBuffer sourceScratchBuffer : register(t0, space0);
RWTexture2DArray<float4> albedoHeightFirstOutput : register(u0, space1);
RWTexture2DArray<float4> normalRoughnessOcclusionFirstOutput : register(u1, space1);
RWTexture2DArray<float4> albedoHeightSecondOutput : register(u2, space1);
RWTexture2DArray<float4> normalRoughnessOcclusionSecondOutput : register(u3, space1);
RWTexture2DArray<float4> albedoHeightThirdOutput : register(u4, space1);
RWTexture2DArray<float4> normalRoughnessOcclusionThirdOutput : register(u5, space1);
RWStructuredBuffer<ProceduralPbrScratchTexel> destinationScratchBuffer : register(u6, space1);
ConstantBuffer<ProceduralPbrDownsampleUniforms> downsampleUniforms : register(b0, space2);
#else
ConstantBuffer<ProceduralPbrDownsampleUniforms> downsampleUniforms;
StructuredBuffer<ProceduralPbrScratchTexel> sourceScratchBuffer;
RWStructuredBuffer<ProceduralPbrScratchTexel> destinationScratchBuffer;
RWTexture2DArray<float4> albedoHeightFirstOutput;
RWTexture2DArray<float4> normalRoughnessOcclusionFirstOutput;
RWTexture2DArray<float4> albedoHeightSecondOutput;
RWTexture2DArray<float4> normalRoughnessOcclusionSecondOutput;
RWTexture2DArray<float4> albedoHeightThirdOutput;
RWTexture2DArray<float4> normalRoughnessOcclusionThirdOutput;
#endif

groupshared ProceduralPbrScratchTexel sharedSourceTexels[8][8];
groupshared ProceduralPbrScratchTexel sharedFirstReducedTexels[4][4];
groupshared ProceduralPbrScratchTexel sharedSecondReducedTexels[2][2];

ProceduralPbrScratchTexel loadSourceScratchTexel(uint linearIndex) {
#ifdef DERIVEAN_DXIL
    return sourceScratchBuffer.Load<ProceduralPbrScratchTexel>(linearIndex * 32u);
#else
    return sourceScratchBuffer[linearIndex];
#endif
}

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 dispatchThreadIdentifier : SV_DispatchThreadID, uint3 groupIdentifier : SV_GroupID,
                 uint3 groupThreadIdentifier : SV_GroupThreadID) {
    const uint sourceExtent = max(downsampleUniforms.sourceExtentAndOptions.x, 1u);
    const uint mipLevelsToEmit = downsampleUniforms.sourceExtentAndOptions.y;
    const bool writeNextScratch = downsampleUniforms.sourceExtentAndOptions.z != 0u;
    const uint firstExtent = max(downsampleUniforms.destinationExtents.x, 1u);
    const uint secondExtent = max(downsampleUniforms.destinationExtents.y, 1u);
    const uint thirdExtent = max(downsampleUniforms.destinationExtents.z, 1u);

    const uint localX = groupThreadIdentifier.x;
    const uint localY = groupThreadIdentifier.y;
    if (dispatchThreadIdentifier.x < sourceExtent && dispatchThreadIdentifier.y < sourceExtent) {
        sharedSourceTexels[localY][localX] =
            loadSourceScratchTexel(dispatchThreadIdentifier.y * sourceExtent + dispatchThreadIdentifier.x);
    }
    GroupMemoryBarrierWithGroupSync();

    const uint2 firstCoordinates = groupIdentifier.xy * 4u + uint2(localX, localY);
    if (localX < 4u && localY < 4u && firstCoordinates.x < firstExtent && firstCoordinates.y < firstExtent) {
        const uint sourceX = localX * 2u;
        const uint sourceY = localY * 2u;
        const ProceduralPbrScratchTexel reducedFirst = reduceFourProceduralPbrTexelsToksvig(
            sharedSourceTexels[sourceY][sourceX], sharedSourceTexels[sourceY][sourceX + 1u],
            sharedSourceTexels[sourceY + 1u][sourceX], sharedSourceTexels[sourceY + 1u][sourceX + 1u]);
        sharedFirstReducedTexels[localY][localX] = reducedFirst;
        albedoHeightFirstOutput[uint3(firstCoordinates, 0u)] = reducedFirst.albedoHeight;
        normalRoughnessOcclusionFirstOutput[uint3(firstCoordinates, 0u)] = reducedFirst.normalRoughnessOcclusion;
    }
    if (mipLevelsToEmit < 2u) {
        return;
    }
    GroupMemoryBarrierWithGroupSync();

    const uint2 secondCoordinates = groupIdentifier.xy * 2u + uint2(localX, localY);
    if (localX < 2u && localY < 2u && secondCoordinates.x < secondExtent && secondCoordinates.y < secondExtent) {
        const uint sourceX = localX * 2u;
        const uint sourceY = localY * 2u;
        const ProceduralPbrScratchTexel reducedSecond = reduceFourProceduralPbrTexelsToksvig(
            sharedFirstReducedTexels[sourceY][sourceX], sharedFirstReducedTexels[sourceY][sourceX + 1u],
            sharedFirstReducedTexels[sourceY + 1u][sourceX], sharedFirstReducedTexels[sourceY + 1u][sourceX + 1u]);
        sharedSecondReducedTexels[localY][localX] = reducedSecond;
        albedoHeightSecondOutput[uint3(secondCoordinates, 0u)] = reducedSecond.albedoHeight;
        normalRoughnessOcclusionSecondOutput[uint3(secondCoordinates, 0u)] = reducedSecond.normalRoughnessOcclusion;
    }
    if (mipLevelsToEmit < 3u) {
        return;
    }
    GroupMemoryBarrierWithGroupSync();

    if (localX == 0u && localY == 0u && groupIdentifier.x < thirdExtent && groupIdentifier.y < thirdExtent) {
        const ProceduralPbrScratchTexel reducedThird = reduceFourProceduralPbrTexelsToksvig(
            sharedSecondReducedTexels[0][0], sharedSecondReducedTexels[0][1],
            sharedSecondReducedTexels[1][0], sharedSecondReducedTexels[1][1]);
        albedoHeightThirdOutput[uint3(groupIdentifier.xy, 0u)] = reducedThird.albedoHeight;
        normalRoughnessOcclusionThirdOutput[uint3(groupIdentifier.xy, 0u)] = reducedThird.normalRoughnessOcclusion;
        if (writeNextScratch) {
            destinationScratchBuffer[groupIdentifier.y * thirdExtent + groupIdentifier.x] = reducedThird;
        }
    }
}
