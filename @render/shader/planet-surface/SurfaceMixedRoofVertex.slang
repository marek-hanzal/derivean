#pragma once

float readMixedContinuousCornerElevation(int2 corner, int paddedVerticesPerSide, uint elevationBase) {
    return loadPackedScalar(elevationBase, uint((corner.y + 1) * paddedVerticesPerSide + (corner.x + 1)));
}

// Strictly corner-pure water boundary elevation clamp over the symmetric 19x19 padded continuous elevation grid.
// Every continuous water cell touching a shared corner (including across same-LOD chunk borders) reads identical
// center and four cardinal neighbor samples, guaranteeing bitwise identical corner elevations and zero mesh tears.
// Open-ocean waves stay below Miche's breaking slope limit (~0.45), whereas sea-ice floe freeboard steps
// (>= 0.20 m over 0.25 m spacing -> slope >= 0.80) and coastal rock cliffs smoothly pull down to the local water plane.
float resolveWaterBoundaryCornerElevation(int2 corner, int paddedVerticesPerSide, uint elevationBase, float spacing,
    float distanceMorph, out float boundaryStepWeightOut) {
    const int paddedColumn = corner.x + 1;
    const int paddedRow = corner.y + 1;
    const float rawContinuous = loadPackedScalar(elevationBase, uint(paddedRow * paddedVerticesPerSide + paddedColumn));
    const float leftElevation =
        loadPackedScalar(elevationBase, uint(paddedRow * paddedVerticesPerSide + (paddedColumn - 1)));
    const float rightElevation =
        loadPackedScalar(elevationBase, uint(paddedRow * paddedVerticesPerSide + (paddedColumn + 1)));
    const float northElevation =
        loadPackedScalar(elevationBase, uint((paddedRow - 1) * paddedVerticesPerSide + paddedColumn));
    const float southElevation =
        loadPackedScalar(elevationBase, uint((paddedRow + 1) * paddedVerticesPerSide + paddedColumn));
    const float minimumCardinalElevation = min(min(leftElevation, rightElevation), min(northElevation, southElevation));
    const float stepDropSlope = (rawContinuous - minimumCardinalElevation) / max(spacing, 1.0e-4);
    boundaryStepWeightOut = smoothstep(0.55, 0.78, stepDropSlope) * (1.0 - distanceMorph);
    return lerp(rawContinuous, minimumCardinalElevation, boundaryStepWeightOut);
}

// Symmetric central difference over the 19x19 padded continuous corner grid matches
// evaluateHeightfieldCornerNormal identically, eliminating 4 m chunk-border normal creases
// and 60 m Mixed-to-Heightfield normal jumps.
float3 evaluateMixedCornerNormal(int2 corner, int paddedVerticesPerSide, uint elevationBase, float2 chunkOrigin,
    float spacing, float radius, bool isContinuousWater, float boundaryStepWeight, float distanceMorph) {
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
        // arise solely from adjacent sea-ice floe steps or coastal cliffs and fade cleanly to 0 at distanceMorph == 1
        // so the 60 m Mixed-to-Heightfield seam has exact normal parity.
        const float boundaryNormalFlatten =
            max(boundaryStepWeight, smoothstep(0.35, 0.55, slopeMagnitude) * (1.0 - distanceMorph));
        continuousNormal = normalize(lerp(continuousNormal, cornerOutward, boundaryNormalFlatten));
    }
    return continuousNormal;
}

PlanetSurfaceVertexOutput drawGeomorphMixedRoof(uint vertexIdentifier, uint instanceIdentifier,
    int cellsPerChunkSide, float radius, bool useIndirectionTable) {
    const uint cellValueWords = uint(cellsPerChunkSide * cellsPerChunkSide) / 4u;
    const int verticesPerSide = cellsPerChunkSide + 1;
    const int paddedVerticesPerSide = verticesPerSide + 2;
    const uint paddedCornerElevationWords = uint((paddedVerticesPerSide * paddedVerticesPerSide + 3) / 4);
    const uint record = resolveSurfaceRecordWord(
        uniforms.regionalGeometry.z, instanceIdentifier, 1u + 3u * cellValueWords + paddedCornerElevationWords,
        useIndirectionTable);
    const float4 chunk = loadSurfaceGeometryWord(record);
    const uint coarseEdges = uint(chunk.w);
    const SurfaceRoofVertex roofVertex = readSurfaceRoofVertex(vertexIdentifier, cellsPerChunkSide, coarseEdges >> 4u);
    const uint cellIndex = uint(roofVertex.cell.y * cellsPerChunkSide + roofVertex.cell.x);

    const uint elevationBase = record + 1u;
    const uint temperatureBase = elevationBase + cellValueWords;
    const uint albedoBase = temperatureBase + cellValueWords;
    const uint continuousElevationBase = albedoBase + cellValueWords;

    const float quantizedElevation = loadPackedScalar(elevationBase, cellIndex);
    const float packedTemperatureWord = loadPackedScalar(temperatureBase, cellIndex);
    const float packedAlbedoWord = loadPackedScalar(albedoBase, cellIndex);
    const float surfaceTemperatureKelvin = unpackSurfaceTemperatureKelvin(packedTemperatureWord);
    const float3 matteAlbedo = unpackSurfaceMatteAlbedo(packedAlbedoWord);
    const float liquidWaterFraction = unpackSurfaceLiquidWaterFraction(packedAlbedoWord);
    const float4 surfaceOpticalChannels = unpackSurfaceOpticalChannels(packedTemperatureWord, packedAlbedoWord);
    const float mineralGrainScale = unpackSurfaceMineralGrainScale(packedTemperatureWord);
    // Open liquid ocean water and breaking whitecap crests evaluate continuously at every distance (zero 25 cm
    // stair terraces); solid rock, beaches, craters, and floating sea-ice floes remain crisp quantized voxels close up.
    const bool isContinuousWater = unpackSurfaceContinuousWaterMesh(packedAlbedoWord);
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
        const float3 rawFirstPoint = projectElevatedRoof(firstChart, rawFirstContinuous, radius);
        const float3 rawSecondPoint = projectElevatedRoof(secondChart, rawSecondContinuous, radius);
        const float3 continuousMidpoint = 0.5 * (rawFirstPoint + rawSecondPoint);
        const float morph =
            evaluateSurfaceGeomorphFactor(length(continuousMidpoint - uniforms.eyeMetersAndRadius.xyz));
        const float firstCornerMorph =
            evaluateSurfaceGeomorphFactor(length(rawFirstPoint - uniforms.eyeMetersAndRadius.xyz));
        const float secondCornerMorph =
            evaluateSurfaceGeomorphFactor(length(rawSecondPoint - uniforms.eyeMetersAndRadius.xyz));
        float firstBoundaryStepWeight = 0.0;
        float secondBoundaryStepWeight = 0.0;
        const float firstContinuous = isContinuousWater
            ? resolveWaterBoundaryCornerElevation(firstCorner, paddedVerticesPerSide, continuousElevationBase, spacing,
                                                  firstCornerMorph, firstBoundaryStepWeight)
            : rawFirstContinuous;
        const float secondContinuous = isContinuousWater
            ? resolveWaterBoundaryCornerElevation(secondCorner, paddedVerticesPerSide, continuousElevationBase, spacing,
                                                  secondCornerMorph, secondBoundaryStepWeight)
            : rawSecondContinuous;
        const bool usePureContinuous = isContinuousWater || morph >= 1.0;
        const float firstMorphed =
            usePureContinuous ? firstContinuous : lerp(quantizedElevation, firstContinuous, morph);
        const float secondMorphed =
            usePureContinuous ? secondContinuous : lerp(quantizedElevation, secondContinuous, morph);
        const float3 firstPoint = projectElevatedRoof(firstChart, firstMorphed, radius);
        const float3 secondPoint = projectElevatedRoof(secondChart, secondMorphed, radius);
        const float3 continuousNormal = normalize(
            evaluateMixedCornerNormal(firstCorner, paddedVerticesPerSide, continuousElevationBase, chunk.xy, spacing,
                                      radius, isContinuousWater, firstBoundaryStepWeight, firstCornerMorph) +
            evaluateMixedCornerNormal(secondCorner, paddedVerticesPerSide, continuousElevationBase, chunk.xy, spacing,
                                      radius, isContinuousWater, secondBoundaryStepWeight, secondCornerMorph));
        const float3 finalNormal =
            usePureContinuous ? continuousNormal : normalize(lerp(outward, continuousNormal, morph));
        return buildHeightfieldVertexOutput(0.5 * (projectSurfaceClip(firstPoint) + projectSurfaceClip(secondPoint)),
            finalNormal, 0.5 * (firstPoint + secondPoint), chart, 0.5 * (firstMorphed + secondMorphed), matteAlbedo,
            surfaceTemperatureKelvin, radius, liquidWaterFraction, surfaceOpticalChannels, mineralGrainScale);
    }
    const float rawContinuousElevation =
        readMixedContinuousCornerElevation(firstCorner, paddedVerticesPerSide, continuousElevationBase);
    const float3 rawContinuousPoint = projectElevatedRoof(chart, rawContinuousElevation, radius);
    const float morph = evaluateSurfaceGeomorphFactor(length(rawContinuousPoint - uniforms.eyeMetersAndRadius.xyz));
    float cornerBoundaryStepWeight = 0.0;
    const float continuousElevation = isContinuousWater
        ? resolveWaterBoundaryCornerElevation(firstCorner, paddedVerticesPerSide, continuousElevationBase, spacing,
                                              morph, cornerBoundaryStepWeight)
        : rawContinuousElevation;
    const bool usePureContinuous = isContinuousWater || morph >= 1.0;
    const float elevation =
        usePureContinuous ? continuousElevation : lerp(quantizedElevation, continuousElevation, morph);
    const float3 point = projectElevatedRoof(chart, elevation, radius);
    const float3 continuousNormal = evaluateMixedCornerNormal(
        firstCorner, paddedVerticesPerSide, continuousElevationBase, chunk.xy, spacing, radius, isContinuousWater,
        cornerBoundaryStepWeight, morph);
    const float3 finalNormal =
        usePureContinuous ? continuousNormal : normalize(lerp(outward, continuousNormal, morph));
    return buildHeightfieldVertexOutput(projectSurfaceClip(point), finalNormal, point, chart, elevation, matteAlbedo,
        surfaceTemperatureKelvin, radius, liquidWaterFraction, surfaceOpticalChannels, mineralGrainScale);
}
