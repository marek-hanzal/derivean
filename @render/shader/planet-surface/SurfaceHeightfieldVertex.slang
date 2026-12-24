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
    float3 point;
    float3 radialNormal;
};

float evaluateHeightfieldElevation(int2 corner, HeightfieldStageLayout layout) {
    const uint paddedIndex = uint((corner.y + 1) * layout.paddedVerticesPerSide + (corner.x + 1));
    return loadPackedScalar(layout.elevationBase, paddedIndex);
}

// Symmetric central difference over the 19x19 padded heightfield grid eliminates equal-size border normal creases.
float3 evaluateHeightfieldCornerNormal(int2 corner, HeightfieldStageLayout layout) {
    const float leftElevation = evaluateHeightfieldElevation(int2(corner.x - 1, corner.y), layout);
    const float rightElevation = evaluateHeightfieldElevation(int2(corner.x + 1, corner.y), layout);
    const float northElevation = evaluateHeightfieldElevation(int2(corner.x, corner.y - 1), layout);
    const float southElevation = evaluateHeightfieldElevation(int2(corner.x, corner.y + 1), layout);
    const float inverseTwoSpacing = 1.0 / (2.0 * layout.spacing);
    const float slopeEast = (rightElevation - leftElevation) * inverseTwoSpacing;
    const float slopeSouth = (southElevation - northElevation) * inverseTwoSpacing;
    return computeSlopeNormalOnChart(layout.chunkOrigin + float2(corner) * layout.spacing, slopeEast, slopeSouth,
                                     layout.radius);
}

PlanetSurfaceVertexOutput buildHeightfieldVertexOutput(float4 clipPosition, float3 radialNormal, float3 point,
    float2 chart, float elevation, float3 matteAlbedo, float temperatureKelvin, float radius,
    float liquidWaterFraction) {
    PlanetSurfaceVertexOutput output;
    output.clipPosition = clipPosition;
    output.radialNormal = radialNormal;
    output.surfaceOffsetFromEyeMeters = point - uniforms.eyeMetersAndRadius.xyz;
    output.planetCenteredPosition = point / radius + float3(0.0, 1.0, 0.0);
    output.materialCoordinatesMeters = float3(chart.x, elevation - 0.5 / float(uniforms.surfaceGrid.z), chart.y);
    output.matteAlbedoAndOcclusion = float4(matteAlbedo, 0.0);
    output.liquidWaterFraction = liquidWaterFraction;
    output.materialFaceAxis = 1u;
    output.emissionRadianceAndTemperature =
        float4(resolveSurfaceEmissionRadiance(temperatureKelvin), temperatureKelvin);
    return output;
}

HeightfieldCornerSample sampleHeightfieldCorner(int2 corner, HeightfieldStageLayout layout) {
    const float2 chart = layout.chunkOrigin + float2(corner) * layout.spacing;
    const uint vertexIndex = uint(corner.y * layout.verticesPerSide + corner.x);
    HeightfieldCornerSample sample;
    sample.elevation = evaluateHeightfieldElevation(corner, layout);
    sample.temperatureKelvin = loadPackedScalar(layout.temperatureBase, vertexIndex);
    const float albedoWord = loadPackedScalar(layout.albedoBase, vertexIndex);
    sample.matteAlbedo = unpackSurfaceMatteAlbedo(albedoWord);
    sample.liquidWaterFraction = unpackSurfaceLiquidWaterFraction(albedoWord);
    sample.point = projectElevatedRoof(chart, sample.elevation, layout.radius);
    sample.radialNormal = evaluateHeightfieldCornerNormal(corner, layout);
    return sample;
}

PlanetSurfaceVertexOutput drawContinuousHeightfield(uint vertexIdentifier, uint instanceIdentifier,
    int cellsPerChunkSide, float radius) {
    const int verticesPerSide = cellsPerChunkSide + 1;
    const int paddedVerticesPerSide = verticesPerSide + 2;
    const uint vertexAttributeWords = uint((verticesPerSide * verticesPerSide + 3) / 4);
    const uint paddedElevationWords = uint((paddedVerticesPerSide * paddedVerticesPerSide + 3) / 4);
    const uint stageWords = paddedElevationWords + 2u * vertexAttributeWords;
    const uint record = uniforms.heightfieldOffset + (2u + stageWords) * instanceIdentifier;
    const float4 chunk = loadSurfaceGeometryWord(record);
    const uint coarseEdges = uint(chunk.w);
    const SurfaceRoofVertex roofVertex = readSurfaceRoofVertex(vertexIdentifier, cellsPerChunkSide, coarseEdges >> 4u);

    HeightfieldStageLayout layout;
    layout.verticesPerSide = verticesPerSide;
    layout.paddedVerticesPerSide = paddedVerticesPerSide;
    layout.elevationBase = record + 2u;
    layout.temperatureBase = layout.elevationBase + paddedElevationWords;
    layout.albedoBase = layout.temperatureBase + vertexAttributeWords;
    layout.chunkOrigin = chunk.xy;
    layout.spacing = chunk.z / float(cellsPerChunkSide);
    layout.radius = radius;

    const float2 chart = chunk.xy + roofVertex.grid * layout.spacing;
    int2 firstCorner;
    int2 secondCorner;
    if (resolveHeightfieldStitchCorners(roofVertex, cellsPerChunkSide, coarseEdges, firstCorner, secondCorner)) {
        const HeightfieldCornerSample firstSample = sampleHeightfieldCorner(firstCorner, layout);
        const HeightfieldCornerSample secondSample = sampleHeightfieldCorner(secondCorner, layout);
        return buildHeightfieldVertexOutput(
            0.5 * (projectSurfaceClip(firstSample.point) + projectSurfaceClip(secondSample.point)),
            normalize(firstSample.radialNormal + secondSample.radialNormal),
            0.5 * (firstSample.point + secondSample.point), chart,
            0.5 * (firstSample.elevation + secondSample.elevation),
            0.5 * (firstSample.matteAlbedo + secondSample.matteAlbedo),
            0.5 * (firstSample.temperatureKelvin + secondSample.temperatureKelvin), radius,
            0.5 * (firstSample.liquidWaterFraction + secondSample.liquidWaterFraction));
    }
    const HeightfieldCornerSample cornerSample = sampleHeightfieldCorner(firstCorner, layout);
    return buildHeightfieldVertexOutput(projectSurfaceClip(cornerSample.point), cornerSample.radialNormal,
        cornerSample.point, chart, cornerSample.elevation, cornerSample.matteAlbedo, cornerSample.temperatureKelvin,
        radius, cornerSample.liquidWaterFraction);
}
