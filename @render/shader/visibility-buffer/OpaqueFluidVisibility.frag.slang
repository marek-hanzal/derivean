// Portable hardware visibility write fragment shader for opaque FluidChannel tiles (consolidated sea ice & molten
// silicate crust): preserves exact fluidPresence < 0.01 alpha-test discard matching shadow & depth passes bit-for-bit.
struct OpaqueFluidVisibilityFragmentInput {
    float4 clipPosition : SV_Position;
    nointerpolation uint packedChannelAndDrawHeader : TEXCOORD0;
    float fluidPresence : TEXCOORD1;
};

[shader("fragment")]
uint2 fragmentMain(OpaqueFluidVisibilityFragmentInput input, uint primitiveIdentifier : SV_PrimitiveID) : SV_Target {
    if (saturate(input.fluidPresence) < 0.01) {
        discard;
    }
    return uint2(input.packedChannelAndDrawHeader, primitiveIdentifier);
}
