#include "planet-surface/PlanetSurfaceUniforms.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b0, space1);
StructuredBuffer<float4> surfaceChunks : register(t0, space0);
#else
ConstantBuffer<PlanetSurfaceUniforms> uniforms;
StructuredBuffer<float4> surfaceChunks;
#endif

float3 projectChart(float2 chartMeters, float radiusMeters) {
    const float2 scaled = chartMeters / radiusMeters;
    const float squaredOffset = dot(scaled, scaled);
    const float length = sqrt(1.0 + squaredOffset);
    return float3(chartMeters.x / length, -radiusMeters * squaredOffset / (length * (1.0 + length)),
        chartMeters.y / length);
}

[shader("vertex")]
PlanetSurfaceVertexOutput vsMain(uint vertexIdentifier : SV_VertexID, uint instanceIdentifier : SV_InstanceID) {
    const float4 chunk = surfaceChunks[instanceIdentifier];
    const int cellsPerChunkSide = int(uniforms.localSunAndCellsPerSide.w);
    int2 grid = int2(vertexIdentifier % (cellsPerChunkSide + 1), vertexIdentifier / (cellsPerChunkSide + 1));
    const uint coarseEdges = uint(chunk.w);
    // Collapse odd boundary vertices onto the preceding even vertex. The resulting edges are
    // whole coarse segments, so the rasterizer sees exactly the same endpoints on both sides.
    if ((grid.x == 0 && (coarseEdges & 1u) != 0) || (grid.x == cellsPerChunkSide && (coarseEdges & 2u) != 0)) {
        grid.y -= grid.y & 1;
    }
    if ((grid.y == 0 && (coarseEdges & 4u) != 0) || (grid.y == cellsPerChunkSide && (coarseEdges & 8u) != 0)) {
        grid.x -= grid.x & 1;
    }
    const float spacing = chunk.z / float(cellsPerChunkSide);
    const float2 chart = chunk.xy + float2(grid) * spacing;
    const float radius = uniforms.eyeMetersAndRadius.w;
    const float3 position = projectChart(chart, radius);
    PlanetSurfaceVertexOutput output;
    output.radialNormal = normalize(float3(chart.x / radius, 1.0, chart.y / radius));
    output.grainRelativeMeters = position.x * uniforms.worldEastAndGrainOffsetX.xyz +
        position.y * uniforms.worldUpAndGrainOffsetY.xyz + position.z * uniforms.worldSouthAndGrainOffsetZ.xyz +
        float3(uniforms.worldEastAndGrainOffsetX.w, uniforms.worldUpAndGrainOffsetY.w, uniforms.worldSouthAndGrainOffsetZ.w);
    output.clipPosition = mul(uniforms.viewProjection, float4(position - uniforms.eyeMetersAndRadius.xyz, 1.0));
    return output;
}
