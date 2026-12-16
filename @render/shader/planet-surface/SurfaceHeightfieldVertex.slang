#pragma once

float3 evaluateHeightfieldCornerNormal(int2 corner, int cellsPerChunkSide, int verticesPerSide, uint elevationBase,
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
    const float2 chart = chunkOrigin + float2(corner) * spacing;
    const float3 outward = normalize(float3(chart.x / radius, 1.0, chart.y / radius));
    const float3 eastTangent = normalize(float3(1.0, 0.0, 0.0) - outward * outward.x);
    const float3 southTangent = normalize(cross(eastTangent, outward));
    return normalize(outward - slopeEast * eastTangent - slopeSouth * southTangent);
}

PlanetSurfaceVertexOutput drawContinuousHeightfield(uint vertexIdentifier, uint instanceIdentifier,
    int cellsPerChunkSide, float radius) {
    const int verticesPerSide = cellsPerChunkSide + 1;
    const uint vertexAttributeWords = uint((verticesPerSide * verticesPerSide + 3) / 4);
    const uint record = uniforms.heightfieldOffset + (1u + 3u * vertexAttributeWords) * instanceIdentifier;
    const float4 chunk = loadSurfaceGeometryWord(record);
    const uint coarseEdges = uint(chunk.w);
    const uint finerEdges = coarseEdges >> 4u;
    const SurfaceRoofVertex roofVertex = readSurfaceRoofVertex(vertexIdentifier, cellsPerChunkSide, finerEdges);
    const float spacing = chunk.z / float(cellsPerChunkSide);

    const uint elevationBase = record + 1u;
    const uint temperatureBase = elevationBase + vertexAttributeWords;
    const uint albedoBase = temperatureBase + vertexAttributeWords;

    const int2 gridCorner = int2(roofVertex.grid);
    const bool regularCorner = all(float2(gridCorner) == roofVertex.grid);
    const bool stitchSouth = regularCorner && (gridCorner.y & 1) != 0 &&
        ((gridCorner.x == 0 && (coarseEdges & 1u) != 0u) ||
         (gridCorner.x == cellsPerChunkSide && (coarseEdges & 2u) != 0u));
    const bool stitchEast = regularCorner && (gridCorner.x & 1) != 0 &&
        ((gridCorner.y == 0 && (coarseEdges & 4u) != 0u) ||
         (gridCorner.y == cellsPerChunkSide && (coarseEdges & 8u) != 0u));

    float2 chart = chunk.xy + roofVertex.grid * spacing;
    float elevation;
    float temperatureKelvin;
    float3 matteAlbedo;
    float3 point;
    float4 clipPosition;
    float3 radialNormal;

    if (!regularCorner || stitchSouth || stitchEast) {
        int2 firstCorner;
        int2 secondCorner;
        if (!regularCorner) {
            const int2 cornerA = int2(round(roofVertex.grid - roofVertex.coarseChordOffset));
            const int2 cornerB = int2(round(roofVertex.grid + roofVertex.coarseChordOffset));
            firstCorner = min(cornerA, cornerB);
            secondCorner = max(cornerA, cornerB);
        } else {
            const int2 delta = int2(stitchEast ? 1 : 0, stitchSouth ? 1 : 0);
            firstCorner = gridCorner - delta;
            secondCorner = gridCorner + delta;
        }
        const uint firstIndex = uint(firstCorner.y * verticesPerSide + firstCorner.x);
        const uint secondIndex = uint(secondCorner.y * verticesPerSide + secondCorner.x);
        const float firstElevation = loadPackedScalar(elevationBase, firstIndex);
        const float secondElevation = loadPackedScalar(elevationBase, secondIndex);
        const float3 firstPoint = projectElevatedRoof(chunk.xy + float2(firstCorner) * spacing, firstElevation, radius);
        const float3 secondPoint =
            projectElevatedRoof(chunk.xy + float2(secondCorner) * spacing, secondElevation, radius);
        point = 0.5 * (firstPoint + secondPoint);
        clipPosition = 0.5 * (projectSurfaceClip(firstPoint) + projectSurfaceClip(secondPoint));
        elevation = 0.5 * (firstElevation + secondElevation);
        temperatureKelvin =
            0.5 * (loadPackedScalar(temperatureBase, firstIndex) + loadPackedScalar(temperatureBase, secondIndex));
        matteAlbedo = 0.5 * (unpackSurfaceMatteAlbedo(loadPackedScalar(albedoBase, firstIndex)) +
                             unpackSurfaceMatteAlbedo(loadPackedScalar(albedoBase, secondIndex)));
        radialNormal = normalize(
            evaluateHeightfieldCornerNormal(firstCorner, cellsPerChunkSide, verticesPerSide, elevationBase, chunk.xy,
                                            spacing, radius) +
            evaluateHeightfieldCornerNormal(secondCorner, cellsPerChunkSide, verticesPerSide, elevationBase, chunk.xy,
                                            spacing, radius));
    } else {
        const uint vertexIndex = uint(gridCorner.y * verticesPerSide + gridCorner.x);
        elevation = loadPackedScalar(elevationBase, vertexIndex);
        temperatureKelvin = loadPackedScalar(temperatureBase, vertexIndex);
        matteAlbedo = unpackSurfaceMatteAlbedo(loadPackedScalar(albedoBase, vertexIndex));
        point = projectElevatedRoof(chart, elevation, radius);
        clipPosition = projectSurfaceClip(point);
        radialNormal = evaluateHeightfieldCornerNormal(gridCorner, cellsPerChunkSide, verticesPerSide, elevationBase,
                                                       chunk.xy, spacing, radius);
    }

    PlanetSurfaceVertexOutput output;
    output.clipPosition = clipPosition;
    output.radialNormal = radialNormal;
    output.surfaceOffsetFromEyeMeters = point - uniforms.eyeMetersAndRadius.xyz;
    output.planetCenteredPosition = point / radius + float3(0.0, 1.0, 0.0);
    output.materialCoordinatesMeters = float3(chart.x, elevation - 0.5 / float(uniforms.surfaceGrid.z), chart.y);
    output.matteAlbedoAndOcclusion = float4(matteAlbedo, 0.0);
    output.materialFaceAxis = 1u;
    output.emissionRadianceAndTemperature =
        float4(resolveSurfaceEmissionRadiance(temperatureKelvin), temperatureKelvin);
    return output;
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
    const uint finerEdges = coarseEdges >> 4u;
    const SurfaceRoofVertex roofVertex = readSurfaceRoofVertex(vertexIdentifier, cellsPerChunkSide, finerEdges);
    const uint cellIndex = uint(roofVertex.cell.y * cellsPerChunkSide + roofVertex.cell.x);

    const uint elevationBase = record + 1u;
    const uint temperatureBase = elevationBase + cellValueWords;
    const uint albedoBase = temperatureBase + cellValueWords;
    const uint continuousElevationBase = albedoBase + cellValueWords;

    const float quantizedElevation = loadPackedScalar(elevationBase, cellIndex);
    const float surfaceTemperatureKelvin = loadPackedScalar(temperatureBase, cellIndex);
    const float3 matteAlbedo = unpackSurfaceMatteAlbedo(loadPackedScalar(albedoBase, cellIndex));
    const float spacing = chunk.z / float(cellsPerChunkSide);

    const int2 gridCorner = int2(roofVertex.grid);
    const bool regularCorner = all(float2(gridCorner) == roofVertex.grid);
    const bool stitchSouth = regularCorner && (gridCorner.y & 1) != 0 &&
        ((gridCorner.x == 0 && (coarseEdges & 1u) != 0u) ||
         (gridCorner.x == cellsPerChunkSide && (coarseEdges & 2u) != 0u));
    const bool stitchEast = regularCorner && (gridCorner.x & 1) != 0 &&
        ((gridCorner.y == 0 && (coarseEdges & 4u) != 0u) ||
         (gridCorner.y == cellsPerChunkSide && (coarseEdges & 8u) != 0u));

    const float2 chart = chunk.xy + roofVertex.grid * spacing;
    const float3 outward = normalize(float3(chart.x / radius, 1.0, chart.y / radius));
    float elevation;
    float3 point;
    float4 clipPosition;
    float3 radialNormal;

    if (!regularCorner || stitchSouth || stitchEast) {
        int2 firstCorner;
        int2 secondCorner;
        if (!regularCorner) {
            const int2 cornerA = int2(round(roofVertex.grid - roofVertex.coarseChordOffset));
            const int2 cornerB = int2(round(roofVertex.grid + roofVertex.coarseChordOffset));
            firstCorner = min(cornerA, cornerB);
            secondCorner = max(cornerA, cornerB);
        } else {
            const int2 delta = int2(stitchEast ? 1 : 0, stitchSouth ? 1 : 0);
            firstCorner = gridCorner - delta;
            secondCorner = gridCorner + delta;
        }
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
        const float firstMorphed = lerp(quantizedElevation, firstContinuous, morph);
        const float secondMorphed = lerp(quantizedElevation, secondContinuous, morph);
        const float3 firstPoint = projectElevatedRoof(firstChart, firstMorphed, radius);
        const float3 secondPoint = projectElevatedRoof(secondChart, secondMorphed, radius);
        point = 0.5 * (firstPoint + secondPoint);
        clipPosition = 0.5 * (projectSurfaceClip(firstPoint) + projectSurfaceClip(secondPoint));
        elevation = 0.5 * (firstMorphed + secondMorphed);
        const float3 continuousNormal = normalize(
            evaluateHeightfieldCornerNormal(firstCorner, cellsPerChunkSide, verticesPerSide, continuousElevationBase,
                                            chunk.xy, spacing, radius) +
            evaluateHeightfieldCornerNormal(secondCorner, cellsPerChunkSide, verticesPerSide, continuousElevationBase,
                                            chunk.xy, spacing, radius));
        radialNormal = normalize(lerp(outward, continuousNormal, morph));
    } else {
        const uint cornerIndex = uint(gridCorner.y * verticesPerSide + gridCorner.x);
        const float continuousElevation = loadPackedScalar(continuousElevationBase, cornerIndex);
        const float3 continuousPoint = projectElevatedRoof(chart, continuousElevation, radius);
        const float morph = evaluateSurfaceGeomorphFactor(length(continuousPoint - uniforms.eyeMetersAndRadius.xyz));
        elevation = lerp(quantizedElevation, continuousElevation, morph);
        point = projectElevatedRoof(chart, elevation, radius);
        clipPosition = projectSurfaceClip(point);
        const float3 continuousNormal = evaluateHeightfieldCornerNormal(
            gridCorner, cellsPerChunkSide, verticesPerSide, continuousElevationBase, chunk.xy, spacing, radius);
        radialNormal = normalize(lerp(outward, continuousNormal, morph));
    }

    PlanetSurfaceVertexOutput output;
    output.clipPosition = clipPosition;
    output.radialNormal = radialNormal;
    output.surfaceOffsetFromEyeMeters = point - uniforms.eyeMetersAndRadius.xyz;
    output.planetCenteredPosition = point / radius + float3(0.0, 1.0, 0.0);
    output.materialCoordinatesMeters = float3(chart.x, elevation - 0.5 / float(uniforms.surfaceGrid.z), chart.y);
    output.matteAlbedoAndOcclusion = float4(matteAlbedo, 0.0);
    output.materialFaceAxis = 1u;
    output.emissionRadianceAndTemperature =
        float4(resolveSurfaceEmissionRadiance(surfaceTemperatureKelvin), surfaceTemperatureKelvin);
    return output;
}
