// Fullscreen triangle vertex shader for the Temporal Super-Resolution RCAS presentation pass.
struct TemporalSuperResolutionVertexOutput {
    float4 clipPosition : SV_Position;
};

[shader("vertex")]
TemporalSuperResolutionVertexOutput vertexMain(uint vertexIdentifier : SV_VertexID) {
    static const float2 clipCoordinates[3] = {
        float2(-1.0, -1.0),
        float2(3.0, -1.0),
        float2(-1.0, 3.0),
    };
    TemporalSuperResolutionVertexOutput output;
    output.clipPosition = float4(clipCoordinates[vertexIdentifier], 0.0, 1.0);
    return output;
}
