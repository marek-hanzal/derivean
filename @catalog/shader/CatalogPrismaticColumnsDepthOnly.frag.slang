// Empty depth-only fragment shader for @catalog's directional prismatic column shadow map pass.
struct CatalogPrismaticDepthOnlyFragmentInput {
    float4 clipPosition : SV_Position;
};

[shader("fragment")]
void fragmentMain(CatalogPrismaticDepthOnlyFragmentInput input) {
    // Hardware writes SV_Position.z directly to the D32_FLOAT shadow depth target.
}
