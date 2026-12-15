#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "planet-surface/SurfaceRoofTopology.slang"
#include "world/PhysicalBlackbodyCommon.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b0, space1);
ByteAddressBuffer surfaceGeometry : register(t0, space0);
#else
ConstantBuffer<PlanetSurfaceUniforms> uniforms;
StructuredBuffer<float4> surfaceGeometry;
#endif

float4 loadSurfaceGeometryWord(uint wordIndex) {
#ifdef DERIVEAN_DXIL
    return surfaceGeometry.Load<float4>(wordIndex * 16u);
#else
    return surfaceGeometry[wordIndex];
#endif
}

float3 unpackSurfaceMatteAlbedo(float packedWord) {
    const uint bits = asuint(packedWord);
    const float3 encoded = float3(
        float(bits & 511u),
        float((bits >> 9u) & 511u),
        float((bits >> 18u) & 511u)
    ) * (1.0 / 511.0);
    return encoded * encoded;
}

float3 resolveSurfaceEmissionRadiance(float surfaceTemperatureKelvin) {
    return surfaceTemperatureKelvin > 0.0 ? computePhysicalBlackbodyLinearColor(surfaceTemperatureKelvin) :
        float3(0.0);
}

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

float4 projectSurfaceClip(float3 point) {
    return mul(uniforms.viewProjection, float4(point - uniforms.eyeMetersAndRadius.xyz, 1.0));
}

float4 projectStitchedSurface(float2 chart, float2 offset, float elevation, float radius, out float3 point) {
    if (all(offset == 0.0)) {
        point = projectElevatedRoof(chart, elevation, radius);
        return projectSurfaceClip(point);
    }
    // Interpolate the actual clip-space endpoints used by the adjacent coarse roof.
    const float3 first = projectElevatedRoof(chart - offset, elevation, radius);
    const float3 second = projectElevatedRoof(chart + offset, elevation, radius);
    point = 0.5 * (first + second);
    return 0.5 * (projectSurfaceClip(first) + projectSurfaceClip(second));
}

PlanetSurfaceVertexOutput drawRegionalWall(uint vertexIdentifier, uint instanceIdentifier, float radius) {
    const uint record = uniforms.regionalGeometry.x + 4u * instanceIdentifier;
    const uint corner[6] = {0u, 1u, 2u, 2u, 1u, 3u};
    const uint vertexIndex = corner[vertexIdentifier];
    const float4 chartEdge = loadSurfaceGeometryWord(record);
    const float4 stitchOffsets = loadSurfaceGeometryWord(record + 1u);
    const float4 wallMetadata = loadSurfaceGeometryWord(record + 2u);
    const float4 wallMaterial = loadSurfaceGeometryWord(record + 3u);
    const uint cornerIndex = asuint(wallMetadata.w);
    const float4 heights = cornerIndex == 0u ? wallMetadata.xxyy : loadSurfaceGeometryWord(cornerIndex);
    const bool useStart = (vertexIndex & 1u) == 0u;
    const float elevation = heights[vertexIndex];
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
    output.surfaceOffsetFromEyeMeters = point - uniforms.eyeMetersAndRadius.xyz;
    output.planetCenteredPosition = point / radius + float3(0.0, 1.0, 0.0);
    // Pre-filter unresolved sub-pixel stair risers toward the macro-surface outward normal so distant gentle
    // planetary slopes remain crisp and moire-free while close voxels and stair steps keep exact wall shading.
    const float3 geometricWallNormal = normalize(cross(tangent, outward));
    const float wallHeightMeters = abs(wallMetadata.y - wallMetadata.x);
    const float eyeDistanceMeters = max(length(output.surfaceOffsetFromEyeMeters), 1.0);
    const float wallSharpness = smoothstep(0.00045, 0.0022, wallHeightMeters / eyeDistanceMeters);
    output.radialNormal = normalize(lerp(outward, geometricWallNormal, wallSharpness));
    output.materialCoordinatesMeters = float3(occupiedCell.x, elevation, occupiedCell.y);
    output.matteAlbedoAndOcclusion = float4(wallMaterial.xyz, wallMaterial.w);
    output.materialFaceAxis = eastFacing ? 0u : 2u;
    output.emissionRadianceAndTemperature = float4(resolveSurfaceEmissionRadiance(wallMetadata.z), wallMetadata.z);
    return output;
}

PlanetSurfaceVertexOutput drawHorizontalSurface(float2 grid, float2 coarseChordOffset, int cellsPerChunkSide,
    float4 chunk, float elevation, float surfaceTemperatureKelvin, float3 matteAlbedoRgb, float radius,
    float verticalSign, float roofOcclusion) {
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
    const float2 stitch = (float2(stitchEast ? 1.0 : 0.0, stitchSouth ? 1.0 : 0.0) + coarseChordOffset) * spacing;
    PlanetSurfaceVertexOutput output;
    output.radialNormal = verticalSign * outward;
    float3 point;
    output.clipPosition = projectStitchedSurface(chart, stitch, elevation, radius, point);
    output.surfaceOffsetFromEyeMeters = point - uniforms.eyeMetersAndRadius.xyz;
    output.planetCenteredPosition = point / radius + float3(0.0, 1.0, 0.0);
    output.materialCoordinatesMeters = float3(chart.x,
        elevation - verticalSign * 0.5 / float(uniforms.surfaceGrid.z), chart.y);
    output.matteAlbedoAndOcclusion = float4(matteAlbedoRgb, roofOcclusion);
    output.materialFaceAxis = 1u;
    output.emissionRadianceAndTemperature =
        float4(resolveSurfaceEmissionRadiance(surfaceTemperatureKelvin), surfaceTemperatureKelvin);
    return output;
}

PlanetSurfaceVertexOutput drawRegionalGap(uint vertexIdentifier, uint instanceIdentifier, int cellsPerChunkSide,
    float radius) {
    const uint record = uniforms.gapOffset + 3u * instanceIdentifier;
    const float4 chunk = loadSurfaceGeometryWord(record);
    const float4 gap = loadSurfaceGeometryWord(record + 1u);
    const float4 material = loadSurfaceGeometryWord(record + 2u);
    const int2 cell = readSurfaceCellCoordinates(uint(gap.w), cellsPerChunkSide);
    // Reverse the ceiling winding. Its occupied voxel is above the face.
    const bool ceiling = vertexIdentifier >= 12u;
    const uint faceVertex = ceiling ? 23u - vertexIdentifier : vertexIdentifier;
    const SurfaceRoofVertex vertex = readSurfaceCellVertex(faceVertex, cell, cellsPerChunkSide, uint(chunk.w) >> 4u);
    return drawHorizontalSurface(vertex.grid, vertex.coarseChordOffset, cellsPerChunkSide, chunk,
        ceiling ? gap.y : gap.x, gap.z, material.xyz, radius, ceiling ? -1.0 : 1.0, material.w);
}

[shader("vertex")]
PlanetSurfaceVertexOutput vertexMain(uint vertexIdentifier : SV_VertexID, uint instanceIdentifier : SV_InstanceID) {
    const int cellsPerChunkSide = int(uniforms.localSunAndCellsPerSide.w);
    const float radius = uniforms.eyeMetersAndRadius.w;
    if (uniforms.surfaceGrid.w == 1u) {
        return drawRegionalGap(vertexIdentifier, instanceIdentifier, cellsPerChunkSide, radius);
    }
    if (uniforms.surfaceGrid.w == 2u) {
        return drawRegionalWall(vertexIdentifier, instanceIdentifier, radius);
    }
    const bool mixedRoof = uniforms.surfaceGrid.w == 3u;
    if (mixedRoof || uniforms.surfaceGrid.w == 4u) {
        const uint cellValueWords = uint(cellsPerChunkSide * cellsPerChunkSide) / 4u;
        const uint mixedStride = 1u + 3u * cellValueWords;
        const uint record = mixedRoof ? uniforms.regionalGeometry.z + mixedStride * instanceIdentifier :
            uniforms.regionalGeometry.w + 2u * instanceIdentifier;
        const float4 chunk = loadSurfaceGeometryWord(record);
        const SurfaceRoofVertex vertex = readSurfaceRoofVertex(vertexIdentifier, cellsPerChunkSide, uint(chunk.w) >> 4u);
        const uint cellIndex = uint(vertex.cell.y * cellsPerChunkSide + vertex.cell.x);
        const float4 uniformWord = loadSurfaceGeometryWord(record + 1u);
        const float elevation = mixedRoof ? loadSurfaceGeometryWord(record + 1u + cellIndex / 4u)[cellIndex % 4u] :
            uniformWord.x;
        const float surfaceTemperatureKelvin = mixedRoof ?
            loadSurfaceGeometryWord(record + 1u + cellValueWords + cellIndex / 4u)[cellIndex % 4u] : uniformWord.y;
        const float packedAlbedo = mixedRoof ?
            loadSurfaceGeometryWord(record + 1u + 2u * cellValueWords + cellIndex / 4u)[cellIndex % 4u] : uniformWord.z;
        return drawHorizontalSurface(vertex.grid, vertex.coarseChordOffset, cellsPerChunkSide, chunk, elevation,
            surfaceTemperatureKelvin, unpackSurfaceMatteAlbedo(packedAlbedo), radius, 1.0, 0.0);
    }
    const int2 grid = int2(vertexIdentifier % (cellsPerChunkSide + 1), vertexIdentifier / (cellsPerChunkSide + 1));
    const float4 uniformWord = loadSurfaceGeometryWord(2u * instanceIdentifier + 1u);
    return drawHorizontalSurface(float2(grid), float2(0.0), cellsPerChunkSide,
        loadSurfaceGeometryWord(2u * instanceIdentifier), uniformWord.x, uniformWord.y,
        unpackSurfaceMatteAlbedo(uniformWord.z), radius, 1.0, 0.0);
}
