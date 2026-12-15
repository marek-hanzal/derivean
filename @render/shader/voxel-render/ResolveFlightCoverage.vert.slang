[shader("vertex")]
float4 vertexMain(uint corner : SV_VertexID) : SV_Position {
    // One triangle clipped to the selected drawable rectangle.
    return float4(corner == 1 ? 3.0 : -1.0, corner == 2 ? 3.0 : -1.0, 0.0, 1.0);
}
