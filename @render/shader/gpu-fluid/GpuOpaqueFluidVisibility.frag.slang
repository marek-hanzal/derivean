// Visibility Buffer fragment writer for GPU Opaque Fluid Meshlets (Channel 4).
#include "visibility-buffer/VisibilityBufferCommon.slang"

struct GpuOpaqueFluidVisibilityFragmentInput {
    float4 clipPosition : SV_Position;
    nointerpolation uint meshletIndex : TEXCOORD0;
    float fluidPresence : TEXCOORD1;
};

[shader("fragment")]
uint2 fragmentMain(GpuOpaqueFluidVisibilityFragmentInput input, uint primitiveIdentifier : SV_PrimitiveID) : SV_Target {
    if (saturate(input.fluidPresence) < 0.01) {
        discard;
    }
    const uint packedHeader =
        (visibilityChannelOpaqueFluid << visibilityChannelShiftBits) |
        (input.meshletIndex & visibilityDrawIdentifierMask);
    return uint2(packedHeader, primitiveIdentifier);
}
