#pragma once

struct HeightfieldStageLayout {
    int verticesPerSide;
    int paddedVerticesPerSide;
    uint elevationBase;
    uint temperatureBase;
    uint albedoBase;
    float2 chunkOrigin;
    float chunkEdgeMeters;
    float spacing;
    float radius;
    float4 geologicalStructure;
    float4 northWestCornerLayerCover;
    float4 northEastCornerLayerCover;
    float4 southWestCornerLayerCover;
    float4 southEastCornerLayerCover;
    float4 chunkLayerRegimesAndIce;
    float4 magmaCornerBulkTemperaturesKelvin;
    bool magmaCrustHeaderValid;
    bool layeredSurfaceEnabled;
};

struct HeightfieldCornerSample {
    float elevation;
    float temperatureKelvin;
    float3 matteAlbedo;
    float liquidWaterFraction;
    float4 surfaceOpticalChannels;
    float mineralGrainScale;
    float3 surfaceLayerCover;
    float macroCurvature;
    float magmaCrustWeight;
    float magmaBulkTemperatureKelvin;
    float3 point;
    float3 radialNormal;
};

float evaluateHeightfieldElevation(int2 corner, HeightfieldStageLayout layout) {
    const uint paddedIndex = uint((corner.y + 1) * layout.paddedVerticesPerSide + (corner.x + 1));
    return loadPackedScalar(layout.elevationBase, paddedIndex);
}

// Angular-kink-gated van Leer (1974) harmonic slope limiter over the 5-point cardinal stencil in the 19x19 padded grid
// preserves equal-size border normal continuity while sharpening cliff escarpment lips (docs/credits.md) and yields
// free signed Laplacian macro-curvature (+ concave pocket, - convex ridge).
float3 evaluateHeightfieldCornerNormal(int2 corner, float centerElevation, HeightfieldStageLayout layout,
                                       out float macroCurvatureOut) {
    const float leftElevation = evaluateHeightfieldElevation(int2(corner.x - 1, corner.y), layout);
    const float rightElevation = evaluateHeightfieldElevation(int2(corner.x + 1, corner.y), layout);
    const float northElevation = evaluateHeightfieldElevation(int2(corner.x, corner.y - 1), layout);
    const float southElevation = evaluateHeightfieldElevation(int2(corner.x, corner.y + 1), layout);
    macroCurvatureOut = clamp(((leftElevation + rightElevation + northElevation + southElevation) * 0.25 -
                               centerElevation) / max(layout.spacing, 0.25), -1.0, 1.0);
    const float inverseSpacing = 1.0 / layout.spacing;
    const float slopeEast =
        evaluateEdgePreservingAxisSlope(leftElevation, centerElevation, rightElevation, inverseSpacing);
    const float slopeSouth =
        evaluateEdgePreservingAxisSlope(northElevation, centerElevation, southElevation, inverseSpacing);
    return computeSlopeNormalOnChart(layout.chunkOrigin + float2(corner) * layout.spacing, slopeEast, slopeSouth,
                                     layout.radius);
}

float3 evaluateHeightfieldCornerLayerCover(int2 corner, HeightfieldStageLayout layout) {
    if (!layout.layeredSurfaceEnabled) return float3(0.0, 0.0, 0.0);
    const float2 normalized = saturate(float2(corner) / max(float(layout.verticesPerSide - 1), 1.0));
    return lerp(lerp(layout.northWestCornerLayerCover.xyz, layout.northEastCornerLayerCover.xyz, normalized.x),
                lerp(layout.southWestCornerLayerCover.xyz, layout.southEastCornerLayerCover.xyz, normalized.x),
                normalized.y);
}

float evaluateHeightfieldCornerMagmaBulkTemperatureKelvin(int2 corner, HeightfieldStageLayout layout) {
    if (!layout.magmaCrustHeaderValid) return 0.0;
    const float2 normalized = saturate(float2(corner) / max(float(layout.verticesPerSide - 1), 1.0));
    return lerp(lerp(layout.magmaCornerBulkTemperaturesKelvin.x, layout.magmaCornerBulkTemperaturesKelvin.y, normalized.x),
                lerp(layout.magmaCornerBulkTemperaturesKelvin.z, layout.magmaCornerBulkTemperaturesKelvin.w, normalized.x),
                normalized.y);
}

PlanetSurfaceVertexOutput buildHeightfieldVertexOutput(float4 clipPosition, float3 radialNormal, float3 point,
    float2 chart, float elevation, float3 matteAlbedo, float temperatureKelvin, float radius,
    float liquidWaterFraction, float4 surfaceOpticalChannels, float mineralGrainScale, float4 geologicalStructure,
    float4 surfaceLayerCoverAndCurvature, float4 chunkLayerRegimesAndIce, float magmaCrustWeight,
    float magmaBulkTemperatureKelvin) {
    PlanetSurfaceVertexOutput output;
    output.clipPosition = clipPosition;
    output.radialNormal = radialNormal;
    output.surfaceOffsetFromEyeMeters = point - uniforms.eyeMetersAndRadius.xyz;
    output.planetCenteredPosition = point / radius + float3(0.0, 1.0, 0.0);
    output.materialCoordinatesMeters = float3(chart.x, elevation - 0.5 / float(uniforms.surfaceGrid.z), chart.y);
    output.matteAlbedoAndOcclusion = float4(matteAlbedo, 0.0);
    output.liquidWaterAndGrainScale = float2(liquidWaterFraction, mineralGrainScale);
    output.surfaceOpticalChannels = surfaceOpticalChannels;
    output.geologicalStructure = geologicalStructure;
    output.surfaceLayerCoverAndCurvature = surfaceLayerCoverAndCurvature;
    output.chunkLayerRegimesAndIce = chunkLayerRegimesAndIce;
    output.surfaceThermalAndMeltCrust = float4(magmaCrustWeight, magmaBulkTemperatureKelvin, 0.0, temperatureKelvin);
    return output;
}

HeightfieldCornerSample sampleHeightfieldCornerAttributes(int2 corner, HeightfieldStageLayout layout) {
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
    sample.surfaceLayerCover = evaluateHeightfieldCornerLayerCover(corner, layout);
    sample.macroCurvature = 0.0;
    sample.magmaCrustWeight = layout.magmaCrustHeaderValid ? unpackSurfaceMagmaMoltenPlateFlag(temperatureWord) : 0.0;
    sample.magmaBulkTemperatureKelvin = evaluateHeightfieldCornerMagmaBulkTemperatureKelvin(corner, layout);
    sample.point = projectElevatedRoof(chart, sample.elevation, layout.radius);
    sample.radialNormal = float3(0.0, 1.0, 0.0);
    return sample;
}

HeightfieldCornerSample sampleHeightfieldCorner(int2 corner, HeightfieldStageLayout layout) {
    HeightfieldCornerSample sample = sampleHeightfieldCornerAttributes(corner, layout);
    sample.radialNormal = evaluateHeightfieldCornerNormal(corner, sample.elevation, layout, sample.macroCurvature);
    return sample;
}

HeightfieldStageLayout buildHeightfieldStageLayout(uint record, float4 chunk, int cellsPerChunkSide, float radius) {
    const int verticesPerSide = cellsPerChunkSide + 1;
    const int paddedVerticesPerSide = verticesPerSide + 2;
    const uint vertexAttributeWords = uint((verticesPerSide * verticesPerSide + 3) / 4);
    const uint paddedElevationWords = uint((paddedVerticesPerSide * paddedVerticesPerSide + 3) / 4);
    HeightfieldStageLayout layout = (HeightfieldStageLayout)0;
    layout.verticesPerSide = verticesPerSide;
    layout.paddedVerticesPerSide = paddedVerticesPerSide;
    layout.elevationBase = record + 2u;
    layout.temperatureBase = layout.elevationBase + paddedElevationWords;
    layout.albedoBase = layout.temperatureBase + vertexAttributeWords;
    layout.chunkOrigin = chunk.xy;
    layout.chunkEdgeMeters = chunk.z;
    layout.spacing = chunk.z / float(cellsPerChunkSide);
    layout.radius = radius;
    layout.geologicalStructure = loadSurfaceGeometryWord(record + 1u);
    if (verticesPerSide == 17) {
        const float4 albedoTailWord = loadSurfaceGeometryWord(layout.albedoBase + 72u);
        uint lithologyFamily = 0u;
        uint soilRegime = 0u;
        uint vegetationRegime = 0u;
        if (unpackSurfaceChunkLayerRegimes(albedoTailWord.z, lithologyFamily, soilRegime, vegetationRegime)) {
            const float4 temperatureTailWord = loadSurfaceGeometryWord(layout.temperatureBase + 72u);
            layout.northWestCornerLayerCover = unpackSurfaceChunkCornerLayerCover(temperatureTailWord.y);
            layout.northEastCornerLayerCover = unpackSurfaceChunkCornerLayerCover(temperatureTailWord.z);
            layout.southWestCornerLayerCover = unpackSurfaceChunkCornerLayerCover(temperatureTailWord.w);
            layout.southEastCornerLayerCover = unpackSurfaceChunkCornerLayerCover(albedoTailWord.y);
            const float averageGlacialBlueIce =
                0.25 * (layout.northWestCornerLayerCover.w + layout.northEastCornerLayerCover.w +
                        layout.southWestCornerLayerCover.w + layout.southEastCornerLayerCover.w);
            layout.chunkLayerRegimesAndIce = float4(float(lithologyFamily), float(soilRegime), float(vegetationRegime),
                                                    1.0 + saturate(averageGlacialBlueIce));
            layout.layeredSurfaceEnabled = true;
        }
        unpackSurfaceChunkMagmaCrustHeader(albedoTailWord.w, layout.magmaCornerBulkTemperaturesKelvin,
                                           layout.magmaCrustHeaderValid);
    }
    return layout;
}

#include "planet-surface/SurfaceHeightfieldGeomorph.slang"

void resolveHeightfieldRecordAndEdgeFlags(uint instanceIdentifier, int cellsPerChunkSide, bool useIndirectionTable,
                                          out uint recordWordOut, out uint overrideEdgeFlagsOut,
                                          out bool hasOverrideEdgeFlagsOut) {
    const int verticesPerSide = cellsPerChunkSide + 1;
    const int paddedVerticesPerSide = verticesPerSide + 2;
    const uint paddedElevationWords = uint((paddedVerticesPerSide * paddedVerticesPerSide + 3) / 4);
    const uint vertexAttributeWords = uint((verticesPerSide * verticesPerSide + 3) / 4);
    const uint heightfieldWords = 2u + paddedElevationWords + 2u * vertexAttributeWords;
    resolveSurfaceRecordAndEdgeFlags(uniforms.regionalGeometry.z, instanceIdentifier, heightfieldWords,
                                     useIndirectionTable, recordWordOut, overrideEdgeFlagsOut, hasOverrideEdgeFlagsOut);
}

PlanetSurfaceVertexOutput drawIndexedRegularHeightfield(uint vertexIdentifier, uint instanceIdentifier,
    int cellsPerChunkSide, float radius, bool useIndirectionTable) {
    uint record;
    uint overrideEdgeFlags;
    bool hasOverrideEdgeFlags;
    resolveHeightfieldRecordAndEdgeFlags(instanceIdentifier, cellsPerChunkSide, useIndirectionTable, record,
                                         overrideEdgeFlags, hasOverrideEdgeFlags);
    const float4 chunk = loadSurfaceGeometryWord(record);
    const uint coarseEdges = hasOverrideEdgeFlags ? overrideEdgeFlags : uint(chunk.w);
    const HeightfieldStageLayout layout = buildHeightfieldStageLayout(record, chunk, cellsPerChunkSide, radius);
    const uint roofVertexCount = uint(layout.verticesPerSide * layout.verticesPerSide);
    const bool isSkirtVertex = vertexIdentifier >= roofVertexCount;
    uint skirtSide = 0u;
    const int2 gridCorner = isSkirtVertex
        ? resolveIndexedSkirtGridCorner(vertexIdentifier - roofVertexCount, layout.verticesPerSide, cellsPerChunkSide,
                                        skirtSide)
        : int2(int(vertexIdentifier) % layout.verticesPerSide, int(vertexIdentifier) / layout.verticesPerSide);
    PlanetSurfaceVertexOutput output =
        evaluateMorphedHeightfieldGridVertex(gridCorner, coarseEdges, cellsPerChunkSide, layout);
    if (isSkirtVertex) {
        applyHeightfieldSkirtVertex(output, chunk.xy + float2(gridCorner) * layout.spacing, chunk.z, radius,
                                    coarseEdges, skirtSide, true);
    }
    return output;
}

PlanetSurfaceVertexOutput drawContinuousHeightfield(uint vertexIdentifier, uint instanceIdentifier,
    int cellsPerChunkSide, float radius, bool useIndirectionTable) {
    uint record;
    uint overrideEdgeFlags;
    bool hasOverrideEdgeFlags;
    resolveHeightfieldRecordAndEdgeFlags(instanceIdentifier, cellsPerChunkSide, useIndirectionTable, record,
                                         overrideEdgeFlags, hasOverrideEdgeFlags);
    const float4 chunk = loadSurfaceGeometryWord(record);
    const uint coarseEdges = hasOverrideEdgeFlags ? overrideEdgeFlags : uint(chunk.w);
    const HeightfieldStageLayout layout = buildHeightfieldStageLayout(record, chunk, cellsPerChunkSide, radius);
    const uint transitionRoofVertexCount =
        uint(cellsPerChunkSide * cellsPerChunkSide * 6 + 4 * cellsPerChunkSide * 3);
    if (vertexIdentifier >= transitionRoofVertexCount) {
        int2 skirtGridCorner;
        bool isSkirtBottom;
        uint skirtSide;
        resolveTransitionSkirtVertex(vertexIdentifier - transitionRoofVertexCount, cellsPerChunkSide, skirtGridCorner,
                                     isSkirtBottom, skirtSide);
        PlanetSurfaceVertexOutput output =
            evaluateMorphedHeightfieldGridVertex(skirtGridCorner, coarseEdges, cellsPerChunkSide, layout);
        applyHeightfieldSkirtVertex(output, chunk.xy + float2(skirtGridCorner) * layout.spacing, chunk.z, radius,
                                    coarseEdges, skirtSide, isSkirtBottom);
        return output;
    }
    const SurfaceRoofVertex roofVertex = readSurfaceRoofVertex(vertexIdentifier, cellsPerChunkSide, coarseEdges >> 4u);
    const float2 chart = chunk.xy + roofVertex.grid * layout.spacing;
    int2 firstCorner;
    int2 secondCorner;
    if (resolveHeightfieldStitchCorners(roofVertex, cellsPerChunkSide, coarseEdges, firstCorner, secondCorner)) {
        const bool regularCorner = all(float2(int2(roofVertex.grid)) == roofVertex.grid);
        return buildStitchedHeightfieldVertexOutput(firstCorner, secondCorner, chart, layout,
                                                    regularCorner ? 1.0 : 0.0);
    }
    return evaluateMorphedHeightfieldGridVertex(firstCorner, coarseEdges, cellsPerChunkSide, layout);
}
