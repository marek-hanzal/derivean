struct ArchetypeOpaqueFluidDepthFragmentInput {
    float4 clipPosition : SV_Position;
    float fluidPresence : TEXCOORD0;
};

// Matches ArchetypeOpaqueFluid.frag presence discard threshold bit-for-bit so dry channel grid vertices write zero depth.
[shader("fragment")]
void fragmentMain(ArchetypeOpaqueFluidDepthFragmentInput input) {
    if (saturate(input.fluidPresence) < 0.01) {
        discard;
    }
}
