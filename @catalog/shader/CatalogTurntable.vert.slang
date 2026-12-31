// Fullscreen triangle vertex shader for the Archetype Lookdev Catalog 3D turntable viewport.

struct CatalogTurntableVertexOutput {
    precise float4 clipPosition : SV_Position;
    float2 viewportNormalizedPosition : TEXCOORD0;
};

[shader("vertex")]
CatalogTurntableVertexOutput vertexMain(uint vertexIdentifier : SV_VertexID) {
    static const float2 triangleCoordinates[3] = {
        float2(-1.0, -1.0),
        float2(3.0, -1.0),
        float2(-1.0, 3.0),
    };
    const float2 normalizedPoint = triangleCoordinates[vertexIdentifier];
    CatalogTurntableVertexOutput output;
    output.clipPosition = float4(normalizedPoint, 0.0, 1.0);
    output.viewportNormalizedPosition = normalizedPoint;
    return output;
}
