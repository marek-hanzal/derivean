// Hardware Visibility Buffer fragment writer for @catalog's sharp procedural prismatic cooling column meshlets.
struct CatalogPrismaticVisibilityFragmentInput {
    float4 clipPosition : SV_Position;
    nointerpolation uint columnInstanceIndex : TEXCOORD0;
};

[shader("fragment")]
uint2 fragmentMain(CatalogPrismaticVisibilityFragmentInput input, uint primitiveIdentifier : SV_PrimitiveID) : SV_Target {
    return uint2(input.columnInstanceIndex + 1u, primitiveIdentifier);
}
