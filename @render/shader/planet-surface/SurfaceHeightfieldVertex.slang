#pragma once

struct HeightfieldStageLayout {
    int verticesPerSide;
    int paddedVerticesPerSide;
    uint elevationBase;
    uint temperatureBase;
    uint albedoBase;
    float2 chunkOrigin;
    float spacing;
    float radius;
};

struct HeightfieldCornerSample {
    float elevation;
    float temperatureKelvin;
    float3 matteAlbedo;
    float liquidWaterFraction;
    float4 surfaceOpticalChannels;
    float mineralGrainScale;
    float3 point;
    float3 radialNormal;
};

float evaluateHeightfieldElevation(int2 corner, HeightfieldStageLayout layout) {
    const uint paddedIndex = uint((corner.y + 1) * layout.paddedVerticesPerSide + (corner.x + 1));
    return loadPackedScalar(layout.elevationBase, paddedIndex);
}

// Angular-kink-gated van Leer (1974) harmonic slope limiter over the 5-point cardinal stencil in the 19x19 padded grid
// preserves equal-size border normal continuity while sharpening cliff escarpment lips (docs/credits.md).
float3 evaluateHeightfieldCornerNormal(int2 corner, float centerElevation, HeightfieldStageLayout layout) {
    const float leftElevation = evaluateHeightfieldElevation(int2(corner.x - 1, corner.y), layout);
    const float rightElevation = evaluateHeightfieldElevation(int2(corner.x + 1, corner.y), layout);
    const float northElevation = evaluateHeightfieldElevation(int2(corner.x, corner.y - 1), layout);
    const float southElevation = evaluateHeightfieldElevation(int2(corner.x, corner.y + 1), layout);
    const float inverseSpacing = 1.0 / layout.spacing;
    const float slopeEast =
        evaluateEdgePreservingAxisSlope(leftElevation, centerElevation, rightElevation, inverseSpacing);
    const float slopeSouth =
        evaluateEdgePreservingAxisSlope(northElevation, centerElevation, southElevation, inverseSpacing);
    return computeSlopeNormalOnChart(layout.chunkOrigin + float2(corner) * layout.spacing, slopeEast, slopeSouth,
                                     layout.radius);
}

PlanetSurfaceVertexOutput buildHeightfieldVertexOutput(float4 clipPosition, float3 radialNormal, float3 point,
    float2 chart, float elevation, float3 matteAlbedo, float temperatureKelvin, float radius,
    float liquidWaterFraction, float4 surfaceOpticalChannels, float mineralGrainScale) {
    PlanetSurfaceVertexOutput output;
    output.clipPosition = clipPosition;
    output.radialNormal = radialNormal;
    output.surfaceOffsetFromEyeMeters = point - uniforms.eyeMetersAndRadius.xyz;
    output.planetCenteredPosition = point / radius + float3(0.0, 1.0, 0.0);
    output.materialCoordinatesMeters = float3(chart.x, elevation - 0.5 / float(uniforms.surfaceGrid.z), chart.y);
    output.matteAlbedoAndOcclusion = float4(matteAlbedo, 0.0);
    output.liquidWaterAndGrainScale = float2(liquidWaterFraction, mineralGrainScale);
    output.surfaceOpticalChannels = surfaceOpticalChannels;
    output.emissionRadianceAndTemperature =
        float4(resolveSurfaceEmissionRadiance(temperatureKelvin), temperatureKelvin);
    return output;
}

HeightfieldCornerSample sampleHeightfieldCorner(int2 corner, HeightfieldStageLayout layout) {
    const float2 chart = layout.chunkOrigin + float2(corner) * layout.spacing;
    const uint vertexIndex = uint(corner.y * layout.verticesPerSide + corner.x);
    HeightfieldCornerSample sample;
    sample.elevation = evaluateHeightfieldElevation(corner, layout);
    const float temperatureWord = loadPackedScalar(layout.temperatureBase, vertexIndex);
    const float albedoWord = loadPackedScalar(layout.albedoBase, vertexIndex);
    sample.temperatureKelvin = unpackSurfaceTemperatureKelvin(temperatureWord);
    sample.matteAlbedo = unpackSurfaceMatteAlbedo(albedoWord);
    sample.liquidWaterFraction = unpackSurfaceLiquidWaterFraction(albedoWord);
    sample.surfaceOpticalChannels = unpackSurfaceOpticalChannels(temperatureWord, albedoWord);
    sample.mineralGrainScale = unpackSurfaceMineralGrainScale(temperatureWord);
    sample.point = projectElevatedRoof(chart, sample.elevation, layout.radius);
    sample.radialNormal = evaluateHeightfieldCornerNormal(corner, sample.elevation, layout);
    return sample;
}

HeightfieldStageLayout buildHeightfieldStageLayout(uint record, float4 chunk, int cellsPerChunkSide, float radius) {
    const int verticesPerSide = cellsPerChunkSide + 1;
    const int paddedVerticesPerSide = verticesPerSide + 2;
    const uint vertexAttributeWords = uint((verticesPerSide * verticesPerSide + 3) / 4);
    const uint paddedElevationWords = uint((paddedVerticesPerSide * paddedVerticesPerSide + 3) / 4);
    HeightfieldStageLayout layout;
    layout.verticesPerSide = verticesPerSide;
    layout.paddedVerticesPerSide = paddedVerticesPerSide;
    layout.elevationBase = record + 2u;
    layout.temperatureBase = layout.elevationBase + paddedElevationWords;
    layout.albedoBase = layout.temperatureBase + vertexAttributeWords;
    layout.chunkOrigin = chunk.xy;
    layout.spacing = chunk.z / float(cellsPerChunkSide);
    layout.radius = radius;
    return layout;
}

PlanetSurfaceVertexOutput buildStitchedHeightfieldVertexOutput(int2 firstCorner, int2 secondCorner, float2 chart,
    HeightfieldStageLayout layout) {
    const HeightfieldCornerSample firstSample = sampleHeightfieldCorner(firstCorner, layout);
    const HeightfieldCornerSample secondSample = sampleHeightfieldCorner(secondCorner, layout);
    return buildHeightfieldVertexOutput(
        0.5 * (projectSurfaceClip(firstSample.point) + projectSurfaceClip(secondSample.point)),
        normalize(firstSample.radialNormal + secondSample.radialNormal),
        0.5 * (firstSample.point + secondSample.point), chart,
        0.5 * (firstSample.elevation + secondSample.elevation),
        0.5 * (firstSample.matteAlbedo + secondSample.matteAlbedo),
        0.5 * (firstSample.temperatureKelvin + secondSample.temperatureKelvin), layout.radius,
        0.5 * (firstSample.liquidWaterFraction + secondSample.liquidWaterFraction),
        0.5 * (firstSample.surfaceOpticalChannels + secondSample.surfaceOpticalChannels),
        0.5 * (firstSample.mineralGrainScale + secondSample.mineralGrainScale));
}

uint resolveHeightfieldRecordWord(uint instanceIdentifier, int cellsPerChunkSide, bool useIndirectionTable) {
    const int verticesPerSide = cellsPerChunkSide + 1;
    const int paddedVerticesPerSide = verticesPerSide + 2;
    const uint paddedElevationWords = uint((paddedVerticesPerSide * paddedVerticesPerSide + 3) / 4);
    const uint vertexAttributeWords = uint((verticesPerSide * verticesPerSide + 3) / 4);
    const uint heightfieldWords = 2u + paddedElevationWords + 2u * vertexAttributeWords;
    return resolveSurfaceRecordWord(uniforms.regionalGeometry.z, instanceIdentifier, heightfieldWords,
                                    useIndirectionTable);
}

PlanetSurfaceVertexOutput drawIndexedRegularHeightfield(uint vertexIdentifier, uint instanceIdentifier,
    int cellsPerChunkSide, float radius, bool useIndirectionTable) {
    const uint record = resolveHeightfieldRecordWord(instanceIdentifier, cellsPerChunkSide, useIndirectionTable);
    const float4 chunk = loadSurfaceGeometryWord(record);
    const uint coarseEdges = uint(chunk.w);
    const HeightfieldStageLayout layout = buildHeightfieldStageLayout(record, chunk, cellsPerChunkSide, radius);
    const int2 gridCorner = int2(int(vertexIdentifier) % layout.verticesPerSide,
                                 int(vertexIdentifier) / layout.verticesPerSide);
    const float2 chart = chunk.xy + float2(gridCorner) * layout.spacing;
    const bool stitchSouth = (gridCorner.y & 1) != 0 &&
        ((gridCorner.x == 0 && (coarseEdges & 1u) != 0u) ||
         (gridCorner.x == cellsPerChunkSide && (coarseEdges & 2u) != 0u));
    const bool stitchEast = (gridCorner.x & 1) != 0 &&
        ((gridCorner.y == 0 && (coarseEdges & 4u) != 0u) ||
         (gridCorner.y == cellsPerChunkSide && (coarseEdges & 8u) != 0u));
    if (stitchSouth || stitchEast) {
        const int2 delta = int2(stitchEast ? 1 : 0, stitchSouth ? 1 : 0);
        return buildStitchedHeightfieldVertexOutput(gridCorner - delta, gridCorner + delta, chart, layout);
    }
    const HeightfieldCornerSample cornerSample = sampleHeightfieldCorner(gridCorner, layout);
    return buildHeightfieldVertexOutput(projectSurfaceClip(cornerSample.point), cornerSample.radialNormal,
        cornerSample.point, chart, cornerSample.elevation, cornerSample.matteAlbedo, cornerSample.temperatureKelvin,
        radius, cornerSample.liquidWaterFraction, cornerSample.surfaceOpticalChannels, cornerSample.mineralGrainScale);
}

PlanetSurfaceVertexOutput drawContinuousHeightfield(uint vertexIdentifier, uint instanceIdentifier,
    int cellsPerChunkSide, float radius, bool useIndirectionTable) {
    const uint record = resolveHeightfieldRecordWord(instanceIdentifier, cellsPerChunkSide, useIndirectionTable);
    const float4 chunk = loadSurfaceGeometryWord(record);
    const uint coarseEdges = uint(chunk.w);
    const SurfaceRoofVertex roofVertex = readSurfaceRoofVertex(vertexIdentifier, cellsPerChunkSide, coarseEdges >> 4u);
    const HeightfieldStageLayout layout = buildHeightfieldStageLayout(record, chunk, cellsPerChunkSide, radius);
    const float2 chart = chunk.xy + roofVertex.grid * layout.spacing;
    int2 firstCorner;
    int2 secondCorner;
    if (resolveHeightfieldStitchCorners(roofVertex, cellsPerChunkSide, coarseEdges, firstCorner, secondCorner)) {
        return buildStitchedHeightfieldVertexOutput(firstCorner, secondCorner, chart, layout);
    }
    const HeightfieldCornerSample cornerSample = sampleHeightfieldCorner(firstCorner, layout);
    return buildHeightfieldVertexOutput(projectSurfaceClip(cornerSample.point), cornerSample.radialNormal,
        cornerSample.point, chart, cornerSample.elevation, cornerSample.matteAlbedo, cornerSample.temperatureKelvin,
        radius, cornerSample.liquidWaterFraction, cornerSample.surfaceOpticalChannels, cornerSample.mineralGrainScale);
}
