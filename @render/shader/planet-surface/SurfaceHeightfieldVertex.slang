#pragma once

struct HeightfieldStageLayout {
    int verticesPerSide;
    int paddedVerticesPerSide;
    uint primaryElevationBase;
    uint primaryTemperatureBase;
    uint primaryAlbedoBase;
    uint secondaryElevationBase;
    uint secondaryTemperatureBase;
    uint secondaryAlbedoBase;
    float4 blendParameters;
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

float3 computeSlopeNormalOnChart(float2 chart, float slopeEast, float slopeSouth, float radius) {
    const float3 outward = normalize(float3(chart.x / radius, 1.0, chart.y / radius));
    const float3 eastTangent = normalize(float3(1.0, 0.0, 0.0) - outward * outward.x);
    const float3 southTangent = normalize(cross(eastTangent, outward));
    return normalize(outward - slopeEast * eastTangent - slopeSouth * southTangent);
}

float evaluateCascadeBlendWeight(float2 chart, float radius, float4 blendParameters) {
    if (blendParameters.z < 0.5 || blendParameters.y <= blendParameters.x) {
        return 0.0;
    }
    const float3 sampleSurfacePoint = projectChart(chart, radius);
    const float planetDistanceMeters = length(sampleSurfacePoint - uniforms.cascadeAnchorSurfacePointAndReserved.xyz);
    return smoothstep(blendParameters.x, blendParameters.y, planetDistanceMeters);
}

float evaluateHeightfieldBlendedElevation(int2 corner, HeightfieldStageLayout layout) {
    const uint paddedIndex = uint((corner.y + 1) * layout.paddedVerticesPerSide + (corner.x + 1));
    const float primaryElevation = loadPackedScalar(layout.primaryElevationBase, paddedIndex);
    if (layout.blendParameters.z < 0.5) {
        return primaryElevation;
    }
    const float blendWeight = evaluateCascadeBlendWeight(
        layout.chunkOrigin + float2(corner) * layout.spacing, layout.radius, layout.blendParameters);
    if (blendWeight <= 0.0) {
        return primaryElevation;
    }
    return lerp(primaryElevation, loadPackedScalar(layout.secondaryElevationBase, paddedIndex), blendWeight);
}

// Symmetric central difference over the 19x19 padded heightfield grid eliminates equal-size border normal creases.
float3 evaluateHeightfieldBlendedCornerNormal(int2 corner, HeightfieldStageLayout layout) {
    const float leftElevation = evaluateHeightfieldBlendedElevation(int2(corner.x - 1, corner.y), layout);
    const float rightElevation = evaluateHeightfieldBlendedElevation(int2(corner.x + 1, corner.y), layout);
    const float northElevation = evaluateHeightfieldBlendedElevation(int2(corner.x, corner.y - 1), layout);
    const float southElevation = evaluateHeightfieldBlendedElevation(int2(corner.x, corner.y + 1), layout);
    const float inverseTwoSpacing = 1.0 / (2.0 * layout.spacing);
    const float slopeEast = (rightElevation - leftElevation) * inverseTwoSpacing;
    const float slopeSouth = (southElevation - northElevation) * inverseTwoSpacing;
    return computeSlopeNormalOnChart(layout.chunkOrigin + float2(corner) * layout.spacing, slopeEast, slopeSouth,
                                     layout.radius);
}

bool resolveHeightfieldStitchCorners(SurfaceRoofVertex roofVertex, int cellsPerChunkSide, uint coarseEdges,
    out int2 firstCorner, out int2 secondCorner) {
    const int2 gridCorner = int2(roofVertex.grid);
    const bool regularCorner = all(float2(gridCorner) == roofVertex.grid);
    const bool stitchSouth = regularCorner && (gridCorner.y & 1) != 0 &&
        ((gridCorner.x == 0 && (coarseEdges & 1u) != 0u) ||
         (gridCorner.x == cellsPerChunkSide && (coarseEdges & 2u) != 0u));
    const bool stitchEast = regularCorner && (gridCorner.x & 1) != 0 &&
        ((gridCorner.y == 0 && (coarseEdges & 4u) != 0u) ||
         (gridCorner.y == cellsPerChunkSide && (coarseEdges & 8u) != 0u));
    if (!regularCorner) {
        const int2 cornerFirst = int2(round(roofVertex.grid - roofVertex.coarseChordOffset));
        const int2 cornerSecond = int2(round(roofVertex.grid + roofVertex.coarseChordOffset));
        firstCorner = min(cornerFirst, cornerSecond);
        secondCorner = max(cornerFirst, cornerSecond);
        return true;
    }
    if (stitchSouth || stitchEast) {
        const int2 delta = int2(stitchEast ? 1 : 0, stitchSouth ? 1 : 0);
        firstCorner = gridCorner - delta;
        secondCorner = gridCorner + delta;
        return true;
    }
    firstCorner = gridCorner;
    secondCorner = gridCorner;
    return false;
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

HeightfieldCornerSample sampleBlendedHeightfieldCorner(int2 corner, HeightfieldStageLayout layout) {
    const float2 chart = layout.chunkOrigin + float2(corner) * layout.spacing;
    const uint vertexIndex = uint(corner.y * layout.verticesPerSide + corner.x);
    const float blendWeight = evaluateCascadeBlendWeight(chart, layout.radius, layout.blendParameters);
    HeightfieldCornerSample sample;
    sample.elevation = evaluateHeightfieldBlendedElevation(corner, layout);
    const float primaryTemperature = loadPackedScalar(layout.primaryTemperatureBase, vertexIndex);
    const float primaryAlbedoWord = loadPackedScalar(layout.primaryAlbedoBase, vertexIndex);
    const float3 primaryAlbedo = unpackSurfaceMatteAlbedo(primaryAlbedoWord);
    const float primaryLiquidWaterFraction = unpackSurfaceLiquidWaterFraction(primaryAlbedoWord);
    if (blendWeight > 0.0) {
        const float secondaryAlbedoWord = loadPackedScalar(layout.secondaryAlbedoBase, vertexIndex);
        sample.temperatureKelvin =
            lerp(primaryTemperature, loadPackedScalar(layout.secondaryTemperatureBase, vertexIndex), blendWeight);
        sample.matteAlbedo = lerp(primaryAlbedo, unpackSurfaceMatteAlbedo(secondaryAlbedoWord), blendWeight);
        sample.liquidWaterFraction =
            lerp(primaryLiquidWaterFraction, unpackSurfaceLiquidWaterFraction(secondaryAlbedoWord), blendWeight);
    } else {
        sample.temperatureKelvin = primaryTemperature;
        sample.matteAlbedo = primaryAlbedo;
        sample.liquidWaterFraction = primaryLiquidWaterFraction;
    }
    sample.point = projectElevatedRoof(chart, sample.elevation, layout.radius);
    sample.radialNormal = evaluateHeightfieldBlendedCornerNormal(corner, layout);
    return sample;
}

PlanetSurfaceVertexOutput drawContinuousHeightfield(uint vertexIdentifier, uint instanceIdentifier,
    int cellsPerChunkSide, float radius) {
    const int verticesPerSide = cellsPerChunkSide + 1;
    const int paddedVerticesPerSide = verticesPerSide + 2;
    const uint vertexAttributeWords = uint((verticesPerSide * verticesPerSide + 3) / 4);
    const uint paddedElevationWords = uint((paddedVerticesPerSide * paddedVerticesPerSide + 3) / 4);
    const uint stageWords = paddedElevationWords + 2u * vertexAttributeWords;
    const uint record = uniforms.heightfieldOffset + (2u + 2u * stageWords) * instanceIdentifier;
    const float4 chunk = loadSurfaceGeometryWord(record);
    const uint coarseEdges = uint(chunk.w);
    const SurfaceRoofVertex roofVertex = readSurfaceRoofVertex(vertexIdentifier, cellsPerChunkSide, coarseEdges >> 4u);

    HeightfieldStageLayout layout;
    layout.verticesPerSide = verticesPerSide;
    layout.paddedVerticesPerSide = paddedVerticesPerSide;
    layout.primaryElevationBase = record + 2u;
    layout.primaryTemperatureBase = layout.primaryElevationBase + paddedElevationWords;
    layout.primaryAlbedoBase = layout.primaryTemperatureBase + vertexAttributeWords;
    layout.secondaryElevationBase = layout.primaryAlbedoBase + vertexAttributeWords;
    layout.secondaryTemperatureBase = layout.secondaryElevationBase + paddedElevationWords;
    layout.secondaryAlbedoBase = layout.secondaryTemperatureBase + vertexAttributeWords;
    layout.blendParameters = loadSurfaceGeometryWord(record + 1u);
    layout.chunkOrigin = chunk.xy;
    layout.spacing = chunk.z / float(cellsPerChunkSide);
    layout.radius = radius;

    const float2 chart = chunk.xy + roofVertex.grid * layout.spacing;
    int2 firstCorner;
    int2 secondCorner;
    if (resolveHeightfieldStitchCorners(roofVertex, cellsPerChunkSide, coarseEdges, firstCorner, secondCorner)) {
        const HeightfieldCornerSample firstSample = sampleBlendedHeightfieldCorner(firstCorner, layout);
        const HeightfieldCornerSample secondSample = sampleBlendedHeightfieldCorner(secondCorner, layout);
        return buildHeightfieldVertexOutput(
            0.5 * (projectSurfaceClip(firstSample.point) + projectSurfaceClip(secondSample.point)),
            normalize(firstSample.radialNormal + secondSample.radialNormal),
            0.5 * (firstSample.point + secondSample.point), chart,
            0.5 * (firstSample.elevation + secondSample.elevation),
            0.5 * (firstSample.matteAlbedo + secondSample.matteAlbedo),
            0.5 * (firstSample.temperatureKelvin + secondSample.temperatureKelvin), radius,
            0.5 * (firstSample.liquidWaterFraction + secondSample.liquidWaterFraction));
    }
    const HeightfieldCornerSample cornerSample = sampleBlendedHeightfieldCorner(firstCorner, layout);
    return buildHeightfieldVertexOutput(projectSurfaceClip(cornerSample.point), cornerSample.radialNormal,
        cornerSample.point, chart, cornerSample.elevation, cornerSample.matteAlbedo, cornerSample.temperatureKelvin,
        radius, cornerSample.liquidWaterFraction);
}
