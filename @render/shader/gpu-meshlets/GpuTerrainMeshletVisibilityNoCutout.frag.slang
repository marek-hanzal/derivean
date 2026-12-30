// Early-Z-preserving Visibility Buffer fragment writer for Band B/C GPU Terrain Meshlets (Channel 1) when Band A
// cutout is inactive (altitude, orbital, or non-Band-A frames): zero discard instructions keep TBDR Early-Z 100% active.
#include "visibility-buffer/VisibilityBufferCommon.slang"

struct GpuTerrainMeshletVisibilityFragmentInput {
    float4 clipPosition : SV_Position;
    nointerpolation uint meshletIndex : TEXCOORD0;
    float3 chartPositionMeters : TEXCOORD1;
    nointerpolation float4 observerChartAndBandACutout : TEXCOORD2;
};

[shader("fragment")]
uint2 fragmentMain(GpuTerrainMeshletVisibilityFragmentInput input, uint primitiveIdentifier : SV_PrimitiveID) : SV_Target {
    const uint packedHeader =
        (visibilityChannelGpuTerrainMeshlet << visibilityChannelShiftBits) |
        (input.meshletIndex & visibilityDrawIdentifierMask);
    return uint2(packedHeader, primitiveIdentifier);
}
