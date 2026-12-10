#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "planet-surface/SurfaceRoofTopology.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b0, space1);
StructuredBuffer<float4> surfaceGeometry : register(t0, space0);
#else
ConstantBuffer<PlanetSurfaceUniforms> uniforms;
StructuredBuffer<float4> surfaceGeometry;
#endif

float3 projectChart(float2 chartMeters, float radiusMeters) {
    const float2 scaled = chartMeters / radiusMeters;
    const float squaredOffset = dot(scaled, scaled);
    const float length = sqrt(1.0 + squaredOffset);
    return float3(chartMeters.x / length, -radiusMeters * squaredOffset / (length * (1.0 + length)),
        chartMeters.y / length);
}

float3 projectElevatedRoof(float2 chart, float elevation, float radius) {
    return projectChart(chart, radius) + normalize(float3(chart.x / radius, 1.0, chart.y / radius)) * elevation;
}

float4 projectSurfaceClip(float2 chart, float elevation, float radius) {
    return mul(uniforms.viewProjection,
        float4(projectElevatedRoof(chart, elevation, radius) - uniforms.eyeMetersAndRadius.xyz, 1.0));
}

float4 projectStitchedSurface(float2 chart, float2 offset, float elevation, float radius) {
    if (all(offset == 0.0)) return projectSurfaceClip(chart, elevation, radius);
    // Interpolate the actual clip-space endpoints used by the adjacent coarse roof.
    // The odd vertex keeps its own texture address on the chord.
    return 0.5 * (projectSurfaceClip(chart - offset, elevation, radius) +
        projectSurfaceClip(chart + offset, elevation, radius));
}

PlanetSurfaceVertexOutput drawRegionalWall(uint vertexIdentifier, uint instanceIdentifier, float radius) {
    const uint record = uniforms.regionalGeometry.x + 3u * instanceIdentifier;
    const uint corner[6] = {0u, 1u, 2u, 2u, 1u, 3u};
    const uint vertexIndex = corner[vertexIdentifier];
    const float4 chartEdge = surfaceGeometry[record];
    const float4 stitchOffsets = surfaceGeometry[record + 1u];
    const float2 heights = surfaceGeometry[record + 2u].xy;
    const bool useStart = (vertexIndex & 1u) == 0u;
    const float elevation = vertexIndex < 2u ? heights.x : heights.y;
    const float2 chart = useStart ? chartEdge.xy : chartEdge.zw;
    const float2 stitch = useStart ? stitchOffsets.xy : stitchOffsets.zw;
    const float2 edgeDirection = chartEdge.zw - chartEdge.xy;
    const bool eastFacing = edgeDirection.x == 0.0;
    const float2 normal = eastFacing ? float2(-sign(edgeDirection.y), 0.0) : float2(0.0, sign(edgeDirection.x));
    const float2 occupiedCell = chart - normal * (0.5 / float(uniforms.surfaceGrid.z));
    const float3 outward = normalize(float3(chart.x / radius, 1.0, chart.y / radius));
    const float3 tangent = float3(edgeDirection.x, 0.0, edgeDirection.y);

    PlanetSurfaceVertexOutput output;
    output.clipPosition = projectStitchedSurface(chart, stitch, elevation, radius);
    output.radialNormal = normalize(cross(tangent, outward));
    output.materialCoordinatesMeters = float3(occupiedCell.x, elevation, occupiedCell.y);
    output.materialFaceAxis = eastFacing ? 0u : 2u;
    output.solarAltitudeSine = dot(outward, uniforms.localSunAndCellsPerSide.xyz);
    return output;
}

PlanetSurfaceVertexOutput drawSurfaceRoof(float2 grid, float2 coarseChordOffset, int cellsPerChunkSide,
    float4 chunk, float elevation, float radius) {
    const uint coarseEdges = uint(chunk.w);
    const int2 gridCorner = int2(grid);
    const bool regularCorner = all(float2(gridCorner) == grid);
    const bool stitchSouth = regularCorner && (gridCorner.y & 1) != 0 &&
        ((grid.x == 0 && (coarseEdges & 1u) != 0) || (grid.x == cellsPerChunkSide && (coarseEdges & 2u) != 0));
    const bool stitchEast = regularCorner && (gridCorner.x & 1) != 0 &&
        ((grid.y == 0 && (coarseEdges & 4u) != 0) || (grid.y == cellsPerChunkSide && (coarseEdges & 8u) != 0));
    const float spacing = chunk.z / float(cellsPerChunkSide);
    const float2 chart = chunk.xy + float2(grid) * spacing;
    const float3 outward = normalize(float3(chart.x / radius, 1.0, chart.y / radius));
    const float2 stitch = (float2(stitchEast, stitchSouth) + coarseChordOffset) * spacing;
    PlanetSurfaceVertexOutput output;
    output.radialNormal = outward;
    output.clipPosition = projectStitchedSurface(chart, stitch, elevation, radius);
    output.materialCoordinatesMeters = float3(chart.x,
        elevation - 0.5 / float(uniforms.surfaceGrid.z), chart.y);
    output.materialFaceAxis = 1u;
    output.solarAltitudeSine = dot(outward, uniforms.localSunAndCellsPerSide.xyz);
    return output;
}

[shader("vertex")]
PlanetSurfaceVertexOutput vsMain(uint vertexIdentifier : SV_VertexID, uint instanceIdentifier : SV_InstanceID) {
    const int cellsPerChunkSide = int(uniforms.localSunAndCellsPerSide.w);
    const float radius = uniforms.eyeMetersAndRadius.w;
    if (uniforms.surfaceGrid.w == 2u) return drawRegionalWall(vertexIdentifier, instanceIdentifier, radius);
    const bool mixedRoof = uniforms.surfaceGrid.w == 3u;
    if (mixedRoof || uniforms.surfaceGrid.w == 4u) {
        const uint mixedStride = 1u + uint(cellsPerChunkSide * cellsPerChunkSide) / 4u;
        const uint record = mixedRoof ? uniforms.regionalGeometry.z + mixedStride * instanceIdentifier :
            uniforms.regionalGeometry.w + 2u * instanceIdentifier;
        const float4 chunk = surfaceGeometry[record];
        const SurfaceRoofVertex vertex = readSurfaceRoofVertex(vertexIdentifier, cellsPerChunkSide, uint(chunk.w) >> 4u);
        const uint cellIndex = uint(vertex.cell.y * cellsPerChunkSide + vertex.cell.x);
        const float elevation = mixedRoof ? surfaceGeometry[record + 1u + cellIndex / 4u][cellIndex % 4u] :
            surfaceGeometry[record + 1u].x;
        return drawSurfaceRoof(vertex.grid, vertex.coarseChordOffset, cellsPerChunkSide, chunk, elevation, radius);
    }
    const int2 grid = int2(vertexIdentifier % (cellsPerChunkSide + 1), vertexIdentifier / (cellsPerChunkSide + 1));
    return drawSurfaceRoof(float2(grid), float2(0.0), cellsPerChunkSide, surfaceGeometry[2u * instanceIdentifier],
        surfaceGeometry[2u * instanceIdentifier + 1u].x, radius);
}
