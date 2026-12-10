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

PlanetSurfaceVertexOutput drawVoxelFace(int2 grid, int cellsPerChunkSide, uint instanceIdentifier, float radius) {
    const SurfaceVoxelFace face = uniforms.voxelFaces[instanceIdentifier];
    const float4 bounds = face.footprintMeters;
    const float4 layers = face.elevationsAndMaterial;
    const float2 fraction = float2(grid) / float(cellsPerChunkSide);
    const bool wall = abs(layers.z) == 1.0;
    const bool eastFacing = wall && bounds.x == bounds.z;
    const bool southFacing = wall && !eastFacing;
    const float2 coordinate = lerp(bounds.xy, bounds.zw, fraction);
    const float elevation = lerp(layers.x, layers.y, eastFacing ? fraction.x : fraction.y);
    const float3 sitePoint = projectChart(coordinate, radius);
    const float3 siteEast = uniforms.heatingPatchEast.xyz;
    const float3 siteSouth = uniforms.heatingPatchSouth.xyz;
    const float3 siteUp = uniforms.heatingPatchUp.xyz;
    const float3 outward = normalize(siteUp + siteEast * (coordinate.x / radius) + siteSouth * (coordinate.y / radius));
    const float3 point = uniforms.heatingPatchOrigin.xyz + siteEast * sitePoint.x + siteUp * sitePoint.y +
        siteSouth * sitePoint.z + outward * elevation;

    PlanetSurfaceVertexOutput output;
    output.clipPosition = mul(uniforms.viewProjection,
        float4(point - uniforms.eyeMetersAndRadius.xyz, 1.0));
    output.planetCenteredPosition = point / radius + float3(0.0, 1.0, 0.0);
    const float3 radialNormal = layers.z == -2.0 ? -outward : outward;
    output.radialNormal = eastFacing ? siteEast * layers.z : southFacing ? siteSouth * layers.z : radialNormal;
    const float3 faceNormal = eastFacing ? float3(layers.z, 0.0, 0.0) :
        southFacing ? float3(0.0, 0.0, layers.z) : float3(0.0, layers.z == -2.0 ? -1.0 : 1.0, 0.0);
    output.materialLayersPerMeter = instanceIdentifier >= uniforms.firstFixtureFaceIndex ?
        uniforms.fixtureLayersPerMeter : float(uniforms.surfaceGrid.z);
    const float3 voxelSizeMeters = 1.0 / float3(uniforms.surfaceGrid.z, output.materialLayersPerMeter, uniforms.surfaceGrid.z);
    // Sample the occupied side of the face on its own lattice.
    output.materialCoordinatesMeters = float3(coordinate.x, elevation, coordinate.y) - faceNormal * (0.5 * voxelSizeMeters);
    output.heatingCoordinates = float3(coordinate, 1.0);
    output.materialRegion = layers.w;
    output.materialFaceAxis = eastFacing ? 0u : southFacing ? 2u : 1u;
    output.terrainElevation = elevation;
    output.solarAltitudeSine = dot(outward, uniforms.localSunAndCellsPerSide.xyz);
    return output;
}

float3 projectElevatedRoof(float2 chart, float elevation, float radius) {
    return projectChart(chart, radius) + normalize(float3(chart.x / radius, 1.0, chart.y / radius)) * elevation;
}

float4 projectSurfaceClip(float3 point) {
    return mul(uniforms.viewProjection, float4(point - uniforms.eyeMetersAndRadius.xyz, 1.0));
}

float4 projectStitchedSurface(float2 chart, float2 offset, float elevation, float radius, out float3 point) {
    if (all(offset == 0.0)) {
        point = projectElevatedRoof(chart, elevation, radius);
        return projectSurfaceClip(point);
    }
    // Interpolate the actual clip-space endpoints used by the adjacent coarse roof.
    // The odd vertex keeps its own texture address on the chord.
    const float3 first = projectElevatedRoof(chart - offset, elevation, radius);
    const float3 second = projectElevatedRoof(chart + offset, elevation, radius);
    point = 0.5 * (first + second);
    return 0.5 * (projectSurfaceClip(first) + projectSurfaceClip(second));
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
    float3 point;
    output.clipPosition = projectStitchedSurface(chart, stitch, elevation, radius, point);
    output.planetCenteredPosition = point / radius + float3(0.0, 1.0, 0.0);
    output.radialNormal = normalize(cross(tangent, outward));
    output.materialCoordinatesMeters = float3(occupiedCell.x, elevation, occupiedCell.y);
    output.heatingCoordinates = 0.0;
    output.materialRegion = 0.0;
    output.materialFaceAxis = eastFacing ? 0u : 2u;
    output.terrainElevation = elevation;
    output.materialLayersPerMeter = float(uniforms.surfaceGrid.z);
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
    const float3 position = projectChart(chart, radius);
    const float3 outward = normalize(float3(chart.x / radius, 1.0, chart.y / radius));
    const float2 stitch = (float2(stitchEast, stitchSouth) + coarseChordOffset) * spacing;
    PlanetSurfaceVertexOutput output;
    output.radialNormal = outward;
    float3 point;
    output.clipPosition = projectStitchedSurface(chart, stitch, elevation, radius, point);
    output.planetCenteredPosition = point / radius + float3(0.0, 1.0, 0.0);
    output.materialCoordinatesMeters = float3(chart.x,
        elevation - 0.5 / float(uniforms.surfaceGrid.z), chart.y);
    output.heatingCoordinates = float3(dot(position, uniforms.heatingPatchEast.xyz) + uniforms.heatingPatchEast.w,
        dot(position, uniforms.heatingPatchSouth.xyz) + uniforms.heatingPatchSouth.w,
        uniforms.heatingPatchUp.y + dot(position / radius, uniforms.heatingPatchUp.xyz));
    output.materialRegion = 0.0;
    output.materialFaceAxis = 1u;
    output.terrainElevation = elevation;
    output.materialLayersPerMeter = float(uniforms.surfaceGrid.z);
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
    if (uniforms.surfaceGrid.w == 1u) return drawVoxelFace(grid, cellsPerChunkSide, instanceIdentifier, radius);
    return drawSurfaceRoof(float2(grid), float2(0.0), cellsPerChunkSide, surfaceGeometry[2u * instanceIdentifier],
        surfaceGeometry[2u * instanceIdentifier + 1u].x, radius);
}
