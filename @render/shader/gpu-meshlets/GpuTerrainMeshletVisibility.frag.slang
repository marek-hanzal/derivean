// Visibility Buffer fragment writer for Band B/C GPU Terrain Meshlets (Channel 1) with exact Band A inner cutout.
#include "visibility-buffer/VisibilityBufferCommon.slang"

struct GpuTerrainMeshletVisibilityFragmentInput {
    float4 clipPosition : SV_Position;
    nointerpolation uint meshletIndex : TEXCOORD0;
    float3 chartPositionMeters : TEXCOORD1;
    nointerpolation float4 observerChartAndBandACutout : TEXCOORD2;
};

[shader("fragment")]
uint2 fragmentMain(GpuTerrainMeshletVisibilityFragmentInput input, uint primitiveIdentifier : SV_PrimitiveID) : SV_Target {
    const float bandACutoutRadiusMeters = input.observerChartAndBandACutout.w;
    if (bandACutoutRadiusMeters > 1.0) {
        const float distanceToObserver =
            length(input.chartPositionMeters - input.observerChartAndBandACutout.xyz);
        if (distanceToObserver < bandACutoutRadiusMeters) {
            discard;
        }
    }
    const uint packedHeader =
        (visibilityChannelGpuTerrainMeshlet << visibilityChannelShiftBits) |
        (input.meshletIndex & visibilityDrawIdentifierMask);
    return uint2(packedHeader, primitiveIdentifier);
}
