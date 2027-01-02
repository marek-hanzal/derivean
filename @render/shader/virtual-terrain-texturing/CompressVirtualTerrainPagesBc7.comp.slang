// Pass 5 of Sparse Virtual Terrain Texturing (Issue #857): indirect 1-pass runtime GPU BC7 (Mode 6 + Mode 5) block
// compressor reading ONLY newly baked 128x128 border-padded pages from the persistent RGBA8 scratch staging atlases
// and writing tightly packed 16-byte uint4 BC7 blocks for both physical atlases (0 workgroups on warm frames).
// Reference: Khronos Data Format Specification v1.3 (BPTC / BC7); van Waveren & Castano (2007-2020) (docs/credits.md).
#include "virtual-terrain-texturing/VirtualTerrainBc7EncoderCore.slang"
#include "virtual-terrain-texturing/VirtualTerrainTexturingShared.slang"

#ifdef DERIVEAN_DXIL
Texture2D<float4> scratchAlbedoRoughnessTexture : register(t0, space0);
Texture2D<float4> scratchNormalDetailTexture : register(t1, space0);
RWStructuredBuffer<uint4> compressedBlocksBuffer : register(u0, space1);
#else
[[vk::binding(0, 0)]] Texture2D<float4> scratchAlbedoRoughnessTexture;
[[vk::binding(1, 0)]] Texture2D<float4> scratchNormalDetailTexture;
[[vk::binding(0, 1)]] RWStructuredBuffer<uint4> compressedBlocksBuffer;
#endif

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 groupIdentifier : SV_GroupID, uint3 groupThreadIdentifier : SV_GroupThreadID) {
    const uint blockCoordinateX = groupIdentifier.x * 8u + groupThreadIdentifier.x;
    const uint blockCoordinateY = groupIdentifier.y * 8u + groupThreadIdentifier.y;
    if (blockCoordinateX >= virtualTerrainPageBlocksPerSide || blockCoordinateY >= virtualTerrainPageBlocksPerSide) {
        return;
    }

    const uint pageAndAtlasIndex = groupIdentifier.z;
    const uint batchPageSlot = pageAndAtlasIndex >> 1u;
    const uint atlasIndex = pageAndAtlasIndex & 1u;
    if (batchPageSlot >= virtualTerrainCompressedBatchPageCapacity) {
        return;
    }

    const uint scratchTileColumn = batchPageSlot % virtualTerrainScratchAtlasColumns;
    const uint scratchTileRow = batchPageSlot / virtualTerrainScratchAtlasColumns;
    const int2 blockOriginTexels = int2(
        int(scratchTileColumn * virtualTerrainPageResolutionTexels + blockCoordinateX * 4u),
        int(scratchTileRow * virtualTerrainPageResolutionTexels + blockCoordinateY * 4u));

    float4 blockTexels[16];
    [unroll]
    for (uint localRow = 0u; localRow < 4u; ++localRow) {
        [unroll]
        for (uint localColumn = 0u; localColumn < 4u; ++localColumn) {
            const int3 sampleCoordinate =
                int3(blockOriginTexels.x + int(localColumn), blockOriginTexels.y + int(localRow), 0);
            const float4 normalizedTexel = (atlasIndex == 0u)
                                               ? scratchAlbedoRoughnessTexture.Load(sampleCoordinate)
                                               : scratchNormalDetailTexture.Load(sampleCoordinate);
            blockTexels[localRow * 4u + localColumn] = saturate(normalizedTexel) * 255.0;
        }
    }

    const uint outputBlockIndex = pageAndAtlasIndex * virtualTerrainPageBlockCount +
                                  blockCoordinateY * virtualTerrainPageBlocksPerSide + blockCoordinateX;
    compressedBlocksBuffer[outputBlockIndex] = encodeVirtualTerrainBlockBc7(blockTexels);
}
