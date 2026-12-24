#pragma once

static const uint waterVoxelRoofChunkDrawWords = 220u;
static const uint waterVoxelQuantizedElevationOffsetWords = 1u;
static const uint waterVoxelAttributeOffsetWords = 65u;
static const uint waterVoxelContinuousElevationOffsetWords = 129u;
static const uint waterWallDrawWords = 4u;
static const float minimumVisibleWaterPresenceWeight = 0.01;

float evaluateWaterGeomorphFactor(float eyeDistanceMeters) {
    const float startMeters = uniforms.geomorphAndOutputParameters.x;
    const float endMeters = uniforms.geomorphAndOutputParameters.y;
    if (endMeters <= startMeters) {
        return 0.0;
    }
    return smoothstep(startMeters, endMeters, eyeDistanceMeters);
}

float4 projectStitchedWaterSurface(float2 chartMeters, float2 stitchOffsetMeters, float elevationMeters,
    float planetRadiusMeters, out float3 chartPointMetersOut) {
    if (all(stitchOffsetMeters == 0.0)) {
        chartPointMetersOut = projectElevatedRoof(chartMeters, elevationMeters, planetRadiusMeters);
        return projectWaterSurfaceClip(chartPointMetersOut);
    }
    const float3 firstPoint = projectElevatedRoof(chartMeters - stitchOffsetMeters, elevationMeters, planetRadiusMeters);
    const float3 secondPoint = projectElevatedRoof(chartMeters + stitchOffsetMeters, elevationMeters, planetRadiusMeters);
    chartPointMetersOut = 0.5 * (firstPoint + secondPoint);
    return 0.5 * (projectWaterSurfaceClip(firstPoint) + projectWaterSurfaceClip(secondPoint));
}

PlanetWaterSurfaceVertexOutput makeDegenerateWaterVertexOutput() {
    PlanetWaterSurfaceVertexOutput output;
    output.clipPosition = float4(0.0, 0.0, 0.0, 0.0);
    output.surfaceNormalChart = float3(0.0, 1.0, 0.0);
    output.surfaceCoordinatesMeters = float3(0.0, 0.0, 0.0);
    output.surfaceOffsetFromEyeMeters = float3(0.0, 0.0, 0.0);
    output.planetCenteredPosition = float3(0.0, 1.0, 0.0);
    output.waterAttributes = float4(0.0, 0.0, 0.0, 0.0);
    output.waterVoxelParameters = float4(0.0, 0.0, 0.0, 0.0);
    output.waterFaceAxis = 1u;
    return output;
}

PlanetWaterSurfaceVertexOutput drawWaterVoxelRoof(uint vertexIdentifier, uint instanceIdentifier,
    int cellsPerChunkSide, int paddedVerticesPerSide, float planetRadiusMeters) {
    const uint recordBaseWord = resolveWaterRecordWord(waterPassUniforms.waterGeometryOffsets.x,
                                                       waterVoxelRoofChunkDrawWords, instanceIdentifier);
    const float4 chunkHeader = loadWaterGeometryWord(recordBaseWord);
    const uint coarseEdges = uint(chunkHeader.w);
    const SurfaceRoofVertex roofVertex = readSurfaceRoofVertex(vertexIdentifier, cellsPerChunkSide, coarseEdges >> 4u);
    const uint cellIndex = uint(roofVertex.cell.y * cellsPerChunkSide + roofVertex.cell.x);

    const uint quantizedElevationBaseWord = recordBaseWord + waterVoxelQuantizedElevationOffsetWords;
    const uint attributeBaseWord = recordBaseWord + waterVoxelAttributeOffsetWords;
    const uint continuousElevationBaseWord = recordBaseWord + waterVoxelContinuousElevationOffsetWords;

    const UnpackedWaterAttributes cellAttributes =
        unpackWaterSurfaceAttributes(loadWaterPackedScalar(attributeBaseWord, cellIndex));
    const float rawPresence = cellAttributes.waterAttributes.y;
    if (rawPresence < 0.05) {
        return makeDegenerateWaterVertexOutput();
    }
    const bool morphOnlyShoreline = rawPresence < 0.5;

    const float quantizedElevationMeters = loadWaterPackedScalar(quantizedElevationBaseWord, cellIndex);
    const float spacingMeters = chunkHeader.z / float(cellsPerChunkSide);
    if (morphOnlyShoreline) {
        const float cellOriginElevationMeters =
            samplePaddedWaterElevationMeters(roofVertex.cell, continuousElevationBaseWord, paddedVerticesPerSide);
        const float2 cellOriginChartMeters = chunkHeader.xy + float2(roofVertex.cell) * spacingMeters;
        const float3 cellOriginPoint =
            projectElevatedRoof(cellOriginChartMeters, cellOriginElevationMeters, planetRadiusMeters);
        // WaterVoxelRoof binds discard-free PlanetWaterSurfaceInterior.frag.slang, so degenerate the entire cell
        // whenever its shoreline presence falls below PlanetWaterSurface.frag.slang's 0.01 cutoff.
        const float cellOriginMorph =
            evaluateWaterGeomorphFactor(length(cellOriginPoint - uniforms.eyeMetersAndRadius.xyz));
        if (smoothstep(0.05, 0.95, cellOriginMorph) < minimumVisibleWaterPresenceWeight) {
            return makeDegenerateWaterVertexOutput();
        }
    }
    const float2 chartMeters = chunkHeader.xy + roofVertex.grid * spacingMeters;

    int2 firstCorner;
    int2 secondCorner;
    if (resolveHeightfieldStitchCorners(roofVertex, cellsPerChunkSide, coarseEdges, firstCorner, secondCorner)) {
        const float firstContinuous =
            samplePaddedWaterElevationMeters(firstCorner, continuousElevationBaseWord, paddedVerticesPerSide);
        const float secondContinuous =
            samplePaddedWaterElevationMeters(secondCorner, continuousElevationBaseWord, paddedVerticesPerSide);
        const float2 firstChart = chunkHeader.xy + float2(firstCorner) * spacingMeters;
        const float2 secondChart = chunkHeader.xy + float2(secondCorner) * spacingMeters;
        const float3 firstContinuousPoint = projectElevatedRoof(firstChart, firstContinuous, planetRadiusMeters);
        const float3 secondContinuousPoint = projectElevatedRoof(secondChart, secondContinuous, planetRadiusMeters);
        const float3 continuousMidpoint = 0.5 * (firstContinuousPoint + secondContinuousPoint);
        const float morph =
            evaluateWaterGeomorphFactor(length(continuousMidpoint - uniforms.eyeMetersAndRadius.xyz));
        const float firstMorphed =
            morphOnlyShoreline ? firstContinuous : lerp(quantizedElevationMeters, firstContinuous, morph);
        const float secondMorphed =
            morphOnlyShoreline ? secondContinuous : lerp(quantizedElevationMeters, secondContinuous, morph);
        const float3 firstPoint = morphOnlyShoreline
            ? firstContinuousPoint
            : projectElevatedRoof(firstChart, firstMorphed, planetRadiusMeters);
        const float3 secondPoint = morphOnlyShoreline
            ? secondContinuousPoint
            : projectElevatedRoof(secondChart, secondMorphed, planetRadiusMeters);
        const float3 continuousNormal = normalize(
            evaluateWaterCornerNormal(firstCorner, continuousElevationBaseWord, paddedVerticesPerSide, chunkHeader.xy,
                                      spacingMeters, planetRadiusMeters) +
            evaluateWaterCornerNormal(secondCorner, continuousElevationBaseWord, paddedVerticesPerSide, chunkHeader.xy,
                                      spacingMeters, planetRadiusMeters));
        float4 outputWaterAttributes = cellAttributes.waterAttributes;
        if (morphOnlyShoreline) {
            outputWaterAttributes.y = max(smoothstep(0.05, 0.95, morph), minimumVisibleWaterPresenceWeight);
        }
        return buildWaterVertexOutput(
            0.5 * (projectWaterSurfaceClip(firstPoint) + projectWaterSurfaceClip(secondPoint)), continuousNormal,
            0.5 * (firstPoint + secondPoint), chartMeters, 0.5 * (firstMorphed + secondMorphed), planetRadiusMeters,
            outputWaterAttributes, float4(cellAttributes.localWaveExposure, 1.0 - morph, 0.0, 0.0), 1u);
    }

    const float continuousElevationMeters =
        samplePaddedWaterElevationMeters(firstCorner, continuousElevationBaseWord, paddedVerticesPerSide);
    const float3 continuousPoint = projectElevatedRoof(chartMeters, continuousElevationMeters, planetRadiusMeters);
    const float morph = evaluateWaterGeomorphFactor(length(continuousPoint - uniforms.eyeMetersAndRadius.xyz));
    const float elevationMeters =
        morphOnlyShoreline ? continuousElevationMeters : lerp(quantizedElevationMeters, continuousElevationMeters, morph);
    const float3 chartPointMeters =
        morphOnlyShoreline ? continuousPoint : projectElevatedRoof(chartMeters, elevationMeters, planetRadiusMeters);
    const float3 continuousNormal = evaluateWaterCornerNormal(
        firstCorner, continuousElevationBaseWord, paddedVerticesPerSide, chunkHeader.xy, spacingMeters,
        planetRadiusMeters);
    float4 outputWaterAttributes = cellAttributes.waterAttributes;
    if (morphOnlyShoreline) {
        outputWaterAttributes.y = max(smoothstep(0.05, 0.95, morph), minimumVisibleWaterPresenceWeight);
    }
    return buildWaterVertexOutput(
        projectWaterSurfaceClip(chartPointMeters), continuousNormal, chartPointMeters, chartMeters, elevationMeters,
        planetRadiusMeters, outputWaterAttributes,
        float4(cellAttributes.localWaveExposure, 1.0 - morph, 0.0, 0.0), 1u);
}

PlanetWaterSurfaceVertexOutput drawWaterVoxelWall(uint vertexIdentifier, uint instanceIdentifier,
    float planetRadiusMeters) {
    const uint recordBaseWord =
        resolveWaterRecordWord(waterPassUniforms.waterGeometryOffsets.x, waterWallDrawWords, instanceIdentifier);
    const uint cornerIndices[6] = {0u, 1u, 2u, 2u, 1u, 3u};
    const uint vertexIndex = cornerIndices[vertexIdentifier];
    const float4 chartEdge = loadWaterGeometryWord(recordBaseWord);
    const float4 cornerElevations = loadWaterGeometryWord(recordBaseWord + 1u);
    const float4 wallAttributes = loadWaterGeometryWord(recordBaseWord + 2u);
    const float4 morphAttributes = loadWaterGeometryWord(recordBaseWord + 3u);

    const float3 startContinuousPoint = projectElevatedRoof(chartEdge.xy, morphAttributes.x, planetRadiusMeters);
    const float3 endContinuousPoint = projectElevatedRoof(chartEdge.zw, morphAttributes.y, planetRadiusMeters);
    const float startMorph =
        evaluateWaterGeomorphFactor(length(startContinuousPoint - uniforms.eyeMetersAndRadius.xyz));
    const float endMorph = evaluateWaterGeomorphFactor(length(endContinuousPoint - uniforms.eyeMetersAndRadius.xyz));
    if (startMorph >= 1.0 && endMorph >= 1.0) {
        return makeDegenerateWaterVertexOutput();
    }

    const bool useStart = (vertexIndex & 1u) == 0u;
    const bool isTopCorner = vertexIndex >= 2u;
    const float2 chartMeters = useStart ? chartEdge.xy : chartEdge.zw;
    const float continuousElevationMeters = useStart ? morphAttributes.x : morphAttributes.y;
    const float morph = useStart ? startMorph : endMorph;
    const float spacingMeters = wallAttributes.y;
    const float2 edgeDirection = chartEdge.zw - chartEdge.xy;
    const float edgeLengthMeters = length(edgeDirection);
    float elevationMeters = lerp(cornerElevations[vertexIndex], continuousElevationMeters, morph);
    if (!isTopCorner && edgeLengthMeters > spacingMeters * 1.01 && morph < 0.999) {
        const float3 referencePoint = projectElevatedRoof(chartMeters, elevationMeters, planetRadiusMeters);
        const float eyeDistanceMeters = length(referencePoint - uniforms.eyeMetersAndRadius.xyz);
        const float chordSagMeters = (edgeLengthMeters * edgeLengthMeters) / (8.0 * planetRadiusMeters);
        const float seamSealMeters = (chordSagMeters + 0.000015 * eyeDistanceMeters) * (1.0 - morph);
        elevationMeters -= seamSealMeters;
    }

    const uint packedFlags = asuint(wallAttributes.w);
    const float2 stitchOffsetMeters = useStart
        ? float2((packedFlags & 1u) != 0u ? spacingMeters : 0.0, (packedFlags & 2u) != 0u ? spacingMeters : 0.0)
        : float2((packedFlags & 4u) != 0u ? spacingMeters : 0.0, (packedFlags & 8u) != 0u ? spacingMeters : 0.0);
    const bool eastFacing = edgeDirection.x == 0.0;
    const float3 outwardNormal = normalize(float3(chartMeters.x / planetRadiusMeters, 1.0,
                                                  chartMeters.y / planetRadiusMeters));
    const float3 tangentVector = float3(edgeDirection.x, 0.0, edgeDirection.y);
    const float3 geometricWallNormal = normalize(cross(tangentVector, outwardNormal));
    const float3 continuousNormal =
        computeSlopeNormalOnChart(chartMeters, morphAttributes.z, morphAttributes.w, planetRadiusMeters);
    // Subtle liquid-meniscus bevel preserves crisp 3D stepped wave walls without raw 90-degree flat-mirror artifacts.
    const float3 finalNormal = normalize(lerp(continuousNormal, geometricWallNormal, 0.20 * (1.0 - morph)));

    float3 chartPointMeters;
    const float4 clipPosition =
        projectStitchedWaterSurface(chartMeters, stitchOffsetMeters, elevationMeters, planetRadiusMeters,
                                    chartPointMeters);
    const UnpackedWaterAttributes unpacked = unpackWaterSurfaceAttributes(wallAttributes.x);
    return buildWaterVertexOutput(
        clipPosition, finalNormal, chartPointMeters, chartMeters, elevationMeters, planetRadiusMeters,
        unpacked.waterAttributes, float4(unpacked.localWaveExposure, 1.0 - morph, 1.0, 0.0), eastFacing ? 0u : 2u);
}
