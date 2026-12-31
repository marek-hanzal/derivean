// Hardware Visibility Buffer fragment writer for procedural sharp prismatic cooling column meshlets (Channel 2).
#include "visibility-buffer/VisibilityBufferCommon.slang"

struct PrismaticColumnVisibilityFragmentInput {
    float4 clipPosition : SV_Position;
    nointerpolation uint columnInstanceIndex : TEXCOORD0;
};

[shader("fragment")]
uint2 fragmentMain(PrismaticColumnVisibilityFragmentInput input, uint primitiveIdentifier : SV_PrimitiveID) : SV_Target {
    const uint packedHeader =
        (visibilityChannelProceduralArchetypeMeshlet << visibilityChannelShiftBits) |
        (input.columnInstanceIndex & visibilityDrawIdentifierMask);
    return uint2(packedHeader, primitiveIdentifier);
}
