#pragma once

bool doesMixedCornerTouchNonWaterCell(int2 corner, int cellsPerChunkSide, uint albedoBase) {
    const int minimumColumn = max(corner.x - 1, 0);
    const int maximumColumn = min(corner.x, cellsPerChunkSide - 1);
    const int minimumRow = max(corner.y - 1, 0);
    const int maximumRow = min(corner.y, cellsPerChunkSide - 1);
    for (int row = minimumRow; row <= maximumRow; ++row) {
        for (int column = minimumColumn; column <= maximumColumn; ++column) {
            const uint neighborIndex = uint(row * cellsPerChunkSide + column);
            if (!unpackSurfaceContinuousWaterMesh(loadPackedScalar(albedoBase, neighborIndex))) {
                return true;
            }
        }
    }
    return false;
}

float readMixedContinuousCornerElevation(int2 corner, int paddedVerticesPerSide, uint elevationBase) {
    return loadPackedScalar(elevationBase, uint((corner.y + 1) * paddedVerticesPerSide + (corner.x + 1)));
}

float resolveWaterSafeCornerElevation(int2 corner, int2 cellCoordinates, int cellsPerChunkSide,
    int paddedVerticesPerSide, uint albedoBase, uint elevationBase, float quantizedElevation, float rawContinuous,
    float distanceMorph, out bool clippedAtSolidBoundaryOut) {
    const float corner00 = readMixedContinuousCornerElevation(cellCoordinates, paddedVerticesPerSide, elevationBase);
    const float corner10 =
        readMixedContinuousCornerElevation(cellCoordinates + int2(1, 0), paddedVerticesPerSide, elevationBase);
    const float corner01 =
        readMixedContinuousCornerElevation(cellCoordinates + int2(0, 1), paddedVerticesPerSide, elevationBase);
    const float corner11 =
        readMixedContinuousCornerElevation(cellCoordinates + int2(1, 1), paddedVerticesPerSide, elevationBase);
    const float cellMinimumCorner = min(min(corner00, corner10), min(corner01, corner11));
    const float cellCornerSpan = max(max(corner00, corner10), max(corner01, corner11)) - cellMinimumCorner;
    const bool touchesSolidInChunk = doesMixedCornerTouchNonWaterCell(corner, cellsPerChunkSide, albedoBase);
    // Steep >0.48 slope (> Miche breaking limit) or solid/ice contact means this corner sampled an elevated rock cliff
    // or floating sea-ice floe freeboard; keep liquid water flush at the local water plane until distance geomorph.
    const bool pulledUpBySolidBoundary =
        touchesSolidInChunk || (rawContinuous > quantizedElevation + 0.135) ||
        (cellCornerSpan > 0.12 && rawContinuous > cellMinimumCorner + 0.05);
    clippedAtSolidBoundaryOut = pulledUpBySolidBoundary;
    if (!pulledUpBySolidBoundary) {
        return rawContinuous;
    }
    const float clampedWaterElevation = min(rawContinuous, min(cellMinimumCorner, quantizedElevation + 0.125));
    return lerp(clampedWaterElevation, rawContinuous, distanceMorph);
}

// Symmetric central difference over the 19x19 padded continuous corner grid matches
// evaluateHeightfieldBlendedCornerNormal identically, eliminating 4 m chunk-border normal creases
// and 60 m Mixed-to-Heightfield normal jumps.
float3 evaluateMixedCornerNormal(int2 corner, int paddedVerticesPerSide, uint elevationBase, float2 chunkOrigin,
    float spacing, float radius, bool isContinuousWater, bool clippedAtSolidBoundary, float distanceMorph) {
    const int paddedColumn = corner.x + 1;
    const int paddedRow = corner.y + 1;
    const float leftElevation =
        loadPackedScalar(elevationBase, uint(paddedRow * paddedVerticesPerSide + (paddedColumn - 1)));
    const float rightElevation =
        loadPackedScalar(elevationBase, uint(paddedRow * paddedVerticesPerSide + (paddedColumn + 1)));
    const float northElevation =
        loadPackedScalar(elevationBase, uint((paddedRow - 1) * paddedVerticesPerSide + paddedColumn));
    const float southElevation =
        loadPackedScalar(elevationBase, uint((paddedRow + 1) * paddedVerticesPerSide + paddedColumn));
    const float inverseTwoSpacing = 1.0 / (2.0 * spacing);
    const float slopeEast = (rightElevation - leftElevation) * inverseTwoSpacing;
    const float slopeSouth = (southElevation - northElevation) * inverseTwoSpacing;
    float3 continuousNormal =
        computeSlopeNormalOnChart(chunkOrigin + float2(corner) * spacing, slopeEast, slopeSouth, radius);
    if (isContinuousWater) {
        const float2 cornerChart = chunkOrigin + float2(corner) * spacing;
        const float3 cornerOutward = normalize(float3(cornerChart.x / radius, 1.0, cornerChart.y / radius));
        const float slopeMagnitude = length(float2(slopeEast, slopeSouth));
        // Physical ocean wave slopes stay below the Miche breaking limit (~0.45); steeper 19x19 finite differences
        // arise solely from adjacent sea-ice floe steps or coastal cliffs and must not darken boundary water triangles.
        const float boundaryNormalFlatten =
            max(clippedAtSolidBoundary ? (1.0 - distanceMorph) : 0.0, smoothstep(0.35, 0.55, slopeMagnitude));
        continuousNormal = normalize(lerp(continuousNormal, cornerOutward, boundaryNormalFlatten));
    }
    return continuousNormal;
}

PlanetSurfaceVertexOutput drawGeomorphMixedRoof(uint vertexIdentifier, uint instanceIdentifier,
    int cellsPerChunkSide, float radius) {
    const uint cellValueWords = uint(cellsPerChunkSide * cellsPerChunkSide) / 4u;
    const int verticesPerSide = cellsPerChunkSide + 1;
    const int paddedVerticesPerSide = verticesPerSide + 2;
    const uint paddedCornerElevationWords = uint((paddedVerticesPerSide * paddedVerticesPerSide + 3) / 4);
    const uint record = uniforms.regionalGeometry.z +
        (1u + 3u * cellValueWords + paddedCornerElevationWords) * instanceIdentifier;
    const float4 chunk = loadSurfaceGeometryWord(record);
    const uint coarseEdges = uint(chunk.w);
    const SurfaceRoofVertex roofVertex = readSurfaceRoofVertex(vertexIdentifier, cellsPerChunkSide, coarseEdges >> 4u);
    const uint cellIndex = uint(roofVertex.cell.y * cellsPerChunkSide + roofVertex.cell.x);

    const uint elevationBase = record + 1u;
    const uint temperatureBase = elevationBase + cellValueWords;
    const uint albedoBase = temperatureBase + cellValueWords;
    const uint continuousElevationBase = albedoBase + cellValueWords;

    const float quantizedElevation = loadPackedScalar(elevationBase, cellIndex);
    const float surfaceTemperatureKelvin = loadPackedScalar(temperatureBase, cellIndex);
    const float packedAlbedoWord = loadPackedScalar(albedoBase, cellIndex);
    const float3 matteAlbedo = unpackSurfaceMatteAlbedo(packedAlbedoWord);
    const float liquidWaterFraction = unpackSurfaceLiquidWaterFraction(packedAlbedoWord);
    // Open liquid ocean water and breaking whitecap crests evaluate continuously at every distance (zero 25 cm
    // stair terraces); solid rock, beaches, craters, and floating sea-ice floes remain crisp quantized voxels close up.
    const bool isContinuousWater = unpackSurfaceContinuousWaterMesh(packedAlbedoWord);
    const float waterContinuousMorphOverride = isContinuousWater ? 1.0 : 0.0;
    const float spacing = chunk.z / float(cellsPerChunkSide);
    const float2 chart = chunk.xy + roofVertex.grid * spacing;
    const float3 outward = normalize(float3(chart.x / radius, 1.0, chart.y / radius));

    int2 firstCorner;
    int2 secondCorner;
    if (resolveHeightfieldStitchCorners(roofVertex, cellsPerChunkSide, coarseEdges, firstCorner, secondCorner)) {
        const float rawFirstContinuous =
            readMixedContinuousCornerElevation(firstCorner, paddedVerticesPerSide, continuousElevationBase);
        const float rawSecondContinuous =
            readMixedContinuousCornerElevation(secondCorner, paddedVerticesPerSide, continuousElevationBase);
        const float2 firstChart = chunk.xy + float2(firstCorner) * spacing;
        const float2 secondChart = chunk.xy + float2(secondCorner) * spacing;
        const float3 continuousMidpoint = 0.5 * (
            projectElevatedRoof(firstChart, rawFirstContinuous, radius) +
            projectElevatedRoof(secondChart, rawSecondContinuous, radius));
        const float morph =
            evaluateSurfaceGeomorphFactor(length(continuousMidpoint - uniforms.eyeMetersAndRadius.xyz));
        bool firstClipped = false;
        bool secondClipped = false;
        const float firstContinuous = isContinuousWater
            ? resolveWaterSafeCornerElevation(firstCorner, roofVertex.cell, cellsPerChunkSide, paddedVerticesPerSide,
                                              albedoBase, continuousElevationBase, quantizedElevation,
                                              rawFirstContinuous, morph, firstClipped)
            : rawFirstContinuous;
        const float secondContinuous = isContinuousWater
            ? resolveWaterSafeCornerElevation(secondCorner, roofVertex.cell, cellsPerChunkSide, paddedVerticesPerSide,
                                              albedoBase, continuousElevationBase, quantizedElevation,
                                              rawSecondContinuous, morph, secondClipped)
            : rawSecondContinuous;
        const float effectiveMorph = max(morph, waterContinuousMorphOverride);
        const float firstMorphed = lerp(quantizedElevation, firstContinuous, effectiveMorph);
        const float secondMorphed = lerp(quantizedElevation, secondContinuous, effectiveMorph);
        const float3 firstPoint = projectElevatedRoof(firstChart, firstMorphed, radius);
        const float3 secondPoint = projectElevatedRoof(secondChart, secondMorphed, radius);
        const float3 continuousNormal = normalize(
            evaluateMixedCornerNormal(firstCorner, paddedVerticesPerSide, continuousElevationBase, chunk.xy, spacing,
                                      radius, isContinuousWater, firstClipped, morph) +
            evaluateMixedCornerNormal(secondCorner, paddedVerticesPerSide, continuousElevationBase, chunk.xy, spacing,
                                      radius, isContinuousWater, secondClipped, morph));
        return buildHeightfieldVertexOutput(0.5 * (projectSurfaceClip(firstPoint) + projectSurfaceClip(secondPoint)),
            normalize(lerp(outward, continuousNormal, effectiveMorph)), 0.5 * (firstPoint + secondPoint), chart,
            0.5 * (firstMorphed + secondMorphed), matteAlbedo, surfaceTemperatureKelvin, radius, liquidWaterFraction);
    }
    const float rawContinuousElevation =
        readMixedContinuousCornerElevation(firstCorner, paddedVerticesPerSide, continuousElevationBase);
    const float3 rawContinuousPoint = projectElevatedRoof(chart, rawContinuousElevation, radius);
    const float morph = evaluateSurfaceGeomorphFactor(length(rawContinuousPoint - uniforms.eyeMetersAndRadius.xyz));
    bool cornerClipped = false;
    const float continuousElevation = isContinuousWater
        ? resolveWaterSafeCornerElevation(firstCorner, roofVertex.cell, cellsPerChunkSide, paddedVerticesPerSide,
                                          albedoBase, continuousElevationBase, quantizedElevation,
                                          rawContinuousElevation, morph, cornerClipped)
        : rawContinuousElevation;
    const float effectiveMorph = max(morph, waterContinuousMorphOverride);
    const float elevation = lerp(quantizedElevation, continuousElevation, effectiveMorph);
    const float3 point = projectElevatedRoof(chart, elevation, radius);
    const float3 continuousNormal = evaluateMixedCornerNormal(
        firstCorner, paddedVerticesPerSide, continuousElevationBase, chunk.xy, spacing, radius, isContinuousWater,
        cornerClipped, morph);
    return buildHeightfieldVertexOutput(projectSurfaceClip(point),
        normalize(lerp(outward, continuousNormal, effectiveMorph)), point, chart, elevation, matteAlbedo,
        surfaceTemperatureKelvin, radius, liquidWaterFraction);
}
