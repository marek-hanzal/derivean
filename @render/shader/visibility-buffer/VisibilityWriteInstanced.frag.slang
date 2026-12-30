// Portable hardware visibility write fragment shader for instanced channels (ArchetypeInstance, DynamicSurfaceVoxel):
// packs (instanceIndex << primitiveBitCount | primitiveIdentifier) into R32G32_UINT payload.y.
struct VisibilityWriteInstancedFragmentInput {
    float4 clipPosition : SV_Position;
    nointerpolation uint packedChannelAndDrawHeader : TEXCOORD0;
    nointerpolation uint resolvedInstanceIndex : TEXCOORD1;
    nointerpolation uint primitiveBitCount : TEXCOORD2;
};

[shader("fragment")]
uint2 fragmentMain(VisibilityWriteInstancedFragmentInput input, uint primitiveIdentifier : SV_PrimitiveID) : SV_Target {
    const uint primitiveMask = (1u << input.primitiveBitCount) - 1u;
    const uint packedInstanceAndPrimitive =
        (input.resolvedInstanceIndex << input.primitiveBitCount) | (primitiveIdentifier & primitiveMask);
    return uint2(input.packedChannelAndDrawHeader, packedInstanceAndPrimitive);
}
