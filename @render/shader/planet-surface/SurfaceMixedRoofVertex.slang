#pragma once

float3 evaluateMixedCornerNormal(int2 corner, int cellsPerChunkSide, int verticesPerSide, uint elevationBase,
    float2 chunkOrigin, float spacing, float radius) {
    const int leftColumn = max(corner.x - 1, 0);
    const int rightColumn = min(corner.x + 1, cellsPerChunkSide);
    const int northRow = max(corner.y - 1, 0);
    const int southRow = min(corner.y + 1, cellsPerChunkSide);
    const float slopeEast =
        (loadPackedScalar(elevationBase, uint(corner.y * verticesPerSide + rightColumn)) -
         loadPackedScalar(elevationBase, uint(corner.y * verticesPerSide + leftColumn))) /
        (float(rightColumn - leftColumn) * spacing);
    const float slopeSouth =
        (loadPackedScalar(elevationBase, uint(southRow * verticesPerSide + corner.x)) -
         loadPackedScalar(elevationBase, uint(northRow * verticesPerSide + corner.x))) /
        (float(southRow - northRow) * spacing);
    return computeSlopeNormalOnChart(chunkOrigin + float2(corner) * spacing, slopeEast, slopeSouth, radius);
}

PlanetSurfaceVertexOutput drawGeomorphMixedRoof(uint vertexIdentifier, uint instanceIdentifier,
    int cellsPerChunkSide, float radius) {
    const uint cellValueWords = uint(cellsPerChunkSide * cellsPerChunkSide) / 4u;
    const int verticesPerSide = cellsPerChunkSide + 1;
    const uint cornerElevationWords = uint((verticesPerSide * verticesPerSide + 3) / 4);
    const uint record = uniforms.regionalGeometry.z +
        (1u + 3u * cellValueWords + cornerElevationWords) * instanceIdentifier;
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
    // Open liquid ocean water evaluates continuously at every distance (zero 25 cm stair terraces);
    // solid rock, beaches, craters, and floating sea-ice floes remain crisp quantized voxels close up.
    const float waterContinuousMorphOverride = liquidWaterFraction >= 0.95 ? 1.0 : 0.0;
    const float spacing = chunk.z / float(cellsPerChunkSide);
    const float2 chart = chunk.xy + roofVertex.grid * spacing;
    const float3 outward = normalize(float3(chart.x / radius, 1.0, chart.y / radius));

    int2 firstCorner;
    int2 secondCorner;
    if (resolveHeightfieldStitchCorners(roofVertex, cellsPerChunkSide, coarseEdges, firstCorner, secondCorner)) {
        const uint firstIndex = uint(firstCorner.y * verticesPerSide + firstCorner.x);
        const uint secondIndex = uint(secondCorner.y * verticesPerSide + secondCorner.x);
        const float firstContinuous = loadPackedScalar(continuousElevationBase, firstIndex);
        const float secondContinuous = loadPackedScalar(continuousElevationBase, secondIndex);
        const float2 firstChart = chunk.xy + float2(firstCorner) * spacing;
        const float2 secondChart = chunk.xy + float2(secondCorner) * spacing;
        const float3 continuousMidpoint = 0.5 * (
            projectElevatedRoof(firstChart, firstContinuous, radius) +
            projectElevatedRoof(secondChart, secondContinuous, radius));
        const float morph =
            evaluateSurfaceGeomorphFactor(length(continuousMidpoint - uniforms.eyeMetersAndRadius.xyz));
        const float effectiveMorph = max(morph, waterContinuousMorphOverride);
        const float firstMorphed = lerp(quantizedElevation, firstContinuous, effectiveMorph);
        const float secondMorphed = lerp(quantizedElevation, secondContinuous, effectiveMorph);
        const float3 firstPoint = projectElevatedRoof(firstChart, firstMorphed, radius);
        const float3 secondPoint = projectElevatedRoof(secondChart, secondMorphed, radius);
        const float3 continuousNormal = normalize(
            evaluateMixedCornerNormal(firstCorner, cellsPerChunkSide, verticesPerSide, continuousElevationBase,
                                      chunk.xy, spacing, radius) +
            evaluateMixedCornerNormal(secondCorner, cellsPerChunkSide, verticesPerSide, continuousElevationBase,
                                      chunk.xy, spacing, radius));
        return buildHeightfieldVertexOutput(0.5 * (projectSurfaceClip(firstPoint) + projectSurfaceClip(secondPoint)),
            normalize(lerp(outward, continuousNormal, effectiveMorph)), 0.5 * (firstPoint + secondPoint), chart,
            0.5 * (firstMorphed + secondMorphed), matteAlbedo, surfaceTemperatureKelvin, radius, liquidWaterFraction);
    }
    const uint cornerIndex = uint(firstCorner.y * verticesPerSide + firstCorner.x);
    const float continuousElevation = loadPackedScalar(continuousElevationBase, cornerIndex);
    const float3 continuousPoint = projectElevatedRoof(chart, continuousElevation, radius);
    const float morph = evaluateSurfaceGeomorphFactor(length(continuousPoint - uniforms.eyeMetersAndRadius.xyz));
    const float effectiveMorph = max(morph, waterContinuousMorphOverride);
    const float elevation = lerp(quantizedElevation, continuousElevation, effectiveMorph);
    const float3 point = projectElevatedRoof(chart, elevation, radius);
    const float3 continuousNormal = evaluateMixedCornerNormal(
        firstCorner, cellsPerChunkSide, verticesPerSide, continuousElevationBase, chunk.xy, spacing, radius);
    return buildHeightfieldVertexOutput(projectSurfaceClip(point),
        normalize(lerp(outward, continuousNormal, effectiveMorph)), point, chart, elevation, matteAlbedo,
        surfaceTemperatureKelvin, radius, liquidWaterFraction);
}
