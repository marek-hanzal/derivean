#include "planet-surface/PlanetSurfaceUniforms.slang"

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
    const float3 point = uniforms.heatingPatchOrigin.xyz + siteEast * sitePoint.x + siteUp * sitePoint.y + siteSouth * sitePoint.z;

    PlanetSurfaceVertexOutput output;
    output.clipPosition = mul(uniforms.viewProjection,
        float4(point + outward * elevation - uniforms.eyeMetersAndRadius.xyz, 1.0));
    const float3 radialNormal = layers.z == -2.0 ? -outward : outward;
    output.radialNormal = eastFacing ? siteEast * layers.z : southFacing ? siteSouth * layers.z : radialNormal;
    const float3 faceNormal = eastFacing ? float3(layers.z, 0.0, 0.0) :
        southFacing ? float3(0.0, 0.0, layers.z) : float3(0.0, layers.z == -2.0 ? -1.0 : 1.0, 0.0);
    const float3 voxelSizeMeters = 1.0 / float3(uniforms.surfaceGrid.z, uniforms.regionalGeometry.y, uniforms.surfaceGrid.z);
    // Use this fixture's original lattice. Sample the occupied voxel at an exact face boundary.
    output.materialCoordinatesMeters = float3(coordinate.x, elevation, coordinate.y) - faceNormal * (0.5 * voxelSizeMeters);
    output.heatingCoordinates = float3(coordinate, 1.0);
    output.materialRegion = layers.w;
    output.wallGrain = wall ? 1u : 0u;
    output.terrainRegion = 0u;
    output.terrainElevation = elevation;
    return output;
}

PlanetSurfaceVertexOutput drawRegionalWall(uint vertexIdentifier, uint instanceIdentifier, float radius) {
    const uint record = uniforms.regionalGeometry.x + 4u * instanceIdentifier;
    const uint corner[6] = {0u, 1u, 2u, 2u, 1u, 3u};
    const float4 vertex = surfaceGeometry[record + corner[vertexIdentifier]];
    const float3 lowerStart = surfaceGeometry[record].xyz;
    const float3 upperStart = surfaceGeometry[record + 2u].xyz;
    const float3 upperEnd = surfaceGeometry[record + 3u].xyz;
    const float3 alongWall = upperEnd - upperStart;
    PlanetSurfaceVertexOutput output;
    output.clipPosition = mul(uniforms.viewProjection, float4(vertex.xyz - uniforms.eyeMetersAndRadius.xyz, 1.0));
    output.radialNormal = normalize(cross(alongWall, upperStart - lowerStart));
    // Undo the radial projection. The wall cuts the same X/Z lattice as the roofs,
    // with an independent layer coordinate that follows the occupied height grid.
    const float2 chart = vertex.xz / (1.0 + vertex.y / radius);
    const float2 insideMaterial = chart - output.radialNormal.xz / (256.0 * float(uniforms.surfaceGrid.z));
    output.materialCoordinatesMeters = float3(insideMaterial.x, vertex.w, insideMaterial.y);
    output.heatingCoordinates = 0.0;
    output.materialRegion = 0.0;
    output.wallGrain = 1u;
    output.terrainRegion = 0u;
    output.terrainElevation = vertex.w;
    return output;
}

[shader("vertex")]
PlanetSurfaceVertexOutput vsMain(uint vertexIdentifier : SV_VertexID, uint instanceIdentifier : SV_InstanceID) {
    const int cellsPerChunkSide = int(uniforms.localSunAndCellsPerSide.w);
    int2 grid = int2(vertexIdentifier % (cellsPerChunkSide + 1), vertexIdentifier / (cellsPerChunkSide + 1));
    const float radius = uniforms.eyeMetersAndRadius.w;
    if (uniforms.surfaceGrid.w == 2u) return drawRegionalWall(vertexIdentifier, instanceIdentifier, radius);
    if (uniforms.surfaceGrid.w != 0u) {
        return drawVoxelFace(grid, cellsPerChunkSide, instanceIdentifier, radius);
    }

    const float4 chunk = surfaceGeometry[2u * instanceIdentifier];
    const float4 terrain = surfaceGeometry[2u * instanceIdentifier + 1u];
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
    const float3 position = projectChart(chart, radius);
    PlanetSurfaceVertexOutput output;
    output.radialNormal = normalize(float3(chart.x / radius, 1.0, chart.y / radius));
    const float3 elevatedPosition = position + output.radialNormal * terrain.x;
    output.clipPosition = mul(uniforms.viewProjection, float4(elevatedPosition - uniforms.eyeMetersAndRadius.xyz, 1.0));
    output.materialCoordinatesMeters = float3(chart.x,
        terrain.x - 0.5 / float(uniforms.regionalGeometry.y), chart.y);
    output.heatingCoordinates = float3(dot(position, uniforms.heatingPatchEast.xyz) + uniforms.heatingPatchEast.w,
        dot(position, uniforms.heatingPatchSouth.xyz) + uniforms.heatingPatchSouth.w,
        uniforms.heatingPatchUp.y + dot(position / radius, uniforms.heatingPatchUp.xyz));
    output.materialRegion = 0.0;
    output.wallGrain = 0u;
    output.terrainRegion = uint(terrain.y);
    output.terrainElevation = terrain.x;
    return output;
}
