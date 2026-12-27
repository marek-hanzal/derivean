#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "planet-surface/PlanetWaterPassUniforms.slang"
#include "planet-surface/SurfaceRoofTopology.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b0, space1);
ConstantBuffer<PlanetWaterPassUniforms> waterPassUniforms : register(b1, space1);
ByteAddressBuffer surfaceGeometry : register(t0, space0);
#else
ConstantBuffer<PlanetSurfaceUniforms> uniforms;
ConstantBuffer<PlanetWaterPassUniforms> waterPassUniforms;
StructuredBuffer<float4> surfaceGeometry;
#endif

static const uint waterSurfaceChunkDrawWords = 202u;
static const uint waterSurfaceElevationOffsetWords = 1u;
static const uint waterSurfaceAttributeOffsetWords = 92u;
static const uint waterSurfaceVelocityOffsetWords = 165u;
static const float maximumWaterSurfaceVelocityMetersPerSecond = 8.0;
static const uint waterArenaIndirectionFlag = 0x80000000u;
static const uint waterArenaWordOffsetMask = 0x1FFFFFFFu;

struct WaterChunkLayout {
    uint elevationBaseWord;
    uint attributeBaseWord;
    uint velocityBaseWord;
    int verticesPerSide;
    int paddedVerticesPerSide;
    float2 chunkOriginMeters;
    float spacingMeters;
    float planetRadiusMeters;
};

struct WaterSurfaceCornerSample {
    float elevationMeters;
    float3 chartPointMeters;
    float3 surfaceNormalChart;
    float4 waterAttributes;
    float3 localWaveExposureAndVelocityChart;
};

float4 loadWaterGeometryWord(uint wordIndex) {
#ifdef DERIVEAN_DXIL
    return surfaceGeometry.Load<float4>(wordIndex * 16u);
#else
    return surfaceGeometry[wordIndex];
#endif
}

float loadWaterPackedScalar(uint baseWordIndex, uint scalarIndex) {
    return loadWaterGeometryWord(baseWordIndex + scalarIndex / 4u)[scalarIndex % 4u];
}

float unpackWaterSurfaceVelocityComponent7Bit(uint encoded) {
    const uint clampedCode = min(encoded & 127u, 126u);
    const float signedNormalized = float(int(clampedCode) - 63) / 63.0;
    return signedNormalized * abs(signedNormalized) * maximumWaterSurfaceVelocityMetersPerSecond;
}

float samplePaddedWaterElevationMeters(int2 corner, WaterChunkLayout layout) {
    return loadWaterPackedScalar(layout.elevationBaseWord,
                                 uint((corner.y + 1) * layout.paddedVerticesPerSide + (corner.x + 1)));
}

float3 evaluateWaterCornerNormal(int2 corner, WaterChunkLayout layout) {
    const float westElevation = samplePaddedWaterElevationMeters(int2(corner.x - 1, corner.y), layout);
    const float eastElevation = samplePaddedWaterElevationMeters(int2(corner.x + 1, corner.y), layout);
    const float northElevation = samplePaddedWaterElevationMeters(int2(corner.x, corner.y - 1), layout);
    const float southElevation = samplePaddedWaterElevationMeters(int2(corner.x, corner.y + 1), layout);
    const float inverseTwoSpacing = 1.0 / (2.0 * layout.spacingMeters);
    return computeSlopeNormalOnChart(layout.chunkOriginMeters + float2(corner) * layout.spacingMeters,
                                     (eastElevation - westElevation) * inverseTwoSpacing,
                                     (southElevation - northElevation) * inverseTwoSpacing, layout.planetRadiusMeters);
}

float3 evaluateWaterCoarseCornerNormal(int2 corner, float centerElevation, WaterChunkLayout layout) {
    const int lastIndex = layout.verticesPerSide - 1;
    const float westElevation = corner.x >= 2
        ? samplePaddedWaterElevationMeters(int2(corner.x - 2, corner.y), layout)
        : (2.0 * samplePaddedWaterElevationMeters(int2(corner.x - 1, corner.y), layout) - centerElevation);
    const float eastElevation = corner.x <= lastIndex - 2
        ? samplePaddedWaterElevationMeters(int2(corner.x + 2, corner.y), layout)
        : (2.0 * samplePaddedWaterElevationMeters(int2(corner.x + 1, corner.y), layout) - centerElevation);
    const float northElevation = corner.y >= 2
        ? samplePaddedWaterElevationMeters(int2(corner.x, corner.y - 2), layout)
        : (2.0 * samplePaddedWaterElevationMeters(int2(corner.x, corner.y - 1), layout) - centerElevation);
    const float southElevation = corner.y <= lastIndex - 2
        ? samplePaddedWaterElevationMeters(int2(corner.x, corner.y + 2), layout)
        : (2.0 * samplePaddedWaterElevationMeters(int2(corner.x, corner.y + 1), layout) - centerElevation);
    const float inverseFourSpacing = 1.0 / (4.0 * layout.spacingMeters);
    return computeSlopeNormalOnChart(layout.chunkOriginMeters + float2(corner) * layout.spacingMeters,
                                     (eastElevation - westElevation) * inverseFourSpacing,
                                     (southElevation - northElevation) * inverseFourSpacing, layout.planetRadiusMeters);
}

WaterSurfaceCornerSample sampleWaterCorner(int2 corner, WaterChunkLayout layout, float normalMorphWeight) {
    const float2 chartMeters = layout.chunkOriginMeters + float2(corner) * layout.spacingMeters;
    const uint vertexIndex = uint(corner.y * layout.verticesPerSide + corner.x);
    const uint attributeBits = asuint(loadWaterPackedScalar(layout.attributeBaseWord, vertexIndex));
    const float normalizedDepth = float((attributeBits >> 23u) & 63u) * (1.0 / 63.0);
    const uint velocityBits = asuint(loadWaterPackedScalar(layout.velocityBaseWord, vertexIndex >> 1u));
    const uint velocityShift = (vertexIndex & 1u) != 0u ? 14u : 0u;
    WaterSurfaceCornerSample sample;
    sample.elevationMeters = samplePaddedWaterElevationMeters(corner, layout);
    sample.chartPointMeters = projectElevatedRoof(chartMeters, sample.elevationMeters, layout.planetRadiusMeters);
    if (normalMorphWeight >= 0.9999) {
        sample.surfaceNormalChart = evaluateWaterCoarseCornerNormal(corner, sample.elevationMeters, layout);
    } else {
        sample.surfaceNormalChart = evaluateWaterCornerNormal(corner, layout);
        if (normalMorphWeight > 1.0e-4) {
            const float3 coarseNormal = evaluateWaterCoarseCornerNormal(corner, sample.elevationMeters, layout);
            sample.surfaceNormalChart = normalize(lerp(sample.surfaceNormalChart, coarseNormal, normalMorphWeight));
        }
    }
    sample.waterAttributes = float4(
        float(attributeBits & 255u) * (1.0 / 255.0),
        float((attributeBits >> 8u) & 15u) * (1.0 / 15.0),
        float((attributeBits >> 12u) & 31u) * (1.0 / 31.0),
        normalizedDepth * normalizedDepth * 256.0);
    sample.localWaveExposureAndVelocityChart = float3(
        float((attributeBits >> 17u) & 63u) * (1.0 / 63.0),
        unpackWaterSurfaceVelocityComponent7Bit(velocityBits >> velocityShift),
        unpackWaterSurfaceVelocityComponent7Bit(velocityBits >> (velocityShift + 7u)));
    return sample;
}

float4 projectWaterSurfaceClip(float3 chartPointMeters) {
    return mul(uniforms.viewProjection, float4(chartPointMeters - uniforms.eyeMetersAndRadius.xyz, 1.0));
}

PlanetWaterSurfaceVertexOutput buildWaterVertexOutput(float4 clipPosition, float3 surfaceNormalChart,
    float3 chartPointMeters, float2 chartMeters, float elevationMeters, float planetRadiusMeters,
    float4 waterAttributes, float3 localWaveExposureAndVelocityChart) {
    PlanetWaterSurfaceVertexOutput output;
    output.clipPosition = clipPosition;
    output.surfaceNormalChart = surfaceNormalChart;
    output.surfaceCoordinatesMeters = float3(chartMeters.x, elevationMeters, chartMeters.y);
    output.surfaceOffsetFromEyeMeters = chartPointMeters - uniforms.eyeMetersAndRadius.xyz;
    output.planetCenteredPosition = chartPointMeters / planetRadiusMeters + float3(0.0, 1.0, 0.0);
    output.waterAttributes = waterAttributes;
    output.localWaveExposureAndVelocityChart = localWaveExposureAndVelocityChart;
    return output;
}

void resolveWaterRecordAndEdgeFlags(uint packedOffsetWords, uint recordWordStride, uint instanceIdentifier,
                                    out uint recordBaseWordOut, out uint overrideEdgeFlagsOut,
                                    out bool hasOverrideEdgeFlagsOut) {
    if ((packedOffsetWords & waterArenaIndirectionFlag) == 0u) {
        recordBaseWordOut = packedOffsetWords + recordWordStride * instanceIdentifier;
        overrideEdgeFlagsOut = 0u;
        hasOverrideEdgeFlagsOut = false;
        return;
    }
    const uint tableBaseWord = packedOffsetWords & ~waterArenaIndirectionFlag;
    const float4 packedPair = loadWaterGeometryWord(tableBaseWord + (instanceIdentifier >> 1u));
    const float2 instanceEntry = (instanceIdentifier & 1u) == 0u ? packedPair.xy : packedPair.zw;
    recordBaseWordOut = asuint(instanceEntry.x) & waterArenaWordOffsetMask;
    overrideEdgeFlagsOut = uint(instanceEntry.y + 0.5);
    hasOverrideEdgeFlagsOut = true;
}

[shader("vertex")]
PlanetWaterSurfaceVertexOutput vertexMain(uint vertexIdentifier : SV_VertexID, uint instanceIdentifier : SV_InstanceID) {
    const int cellsPerChunkSide = int(uniforms.localSunAndCellsPerSide.w);
    uint recordBaseWord;
    uint overrideEdgeFlags;
    bool hasOverrideEdgeFlags;
    resolveWaterRecordAndEdgeFlags(waterPassUniforms.waterGeometryOffsets.x, waterSurfaceChunkDrawWords,
                                   instanceIdentifier, recordBaseWord, overrideEdgeFlags, hasOverrideEdgeFlags);
    const float4 chunkHeader = loadWaterGeometryWord(recordBaseWord);
    const uint coarseEdges = hasOverrideEdgeFlags ? overrideEdgeFlags : uint(chunkHeader.w);
    WaterChunkLayout layout;
    layout.elevationBaseWord = recordBaseWord + waterSurfaceElevationOffsetWords;
    layout.attributeBaseWord = recordBaseWord + waterSurfaceAttributeOffsetWords;
    layout.velocityBaseWord = recordBaseWord + waterSurfaceVelocityOffsetWords;
    layout.verticesPerSide = cellsPerChunkSide + 1;
    layout.paddedVerticesPerSide = layout.verticesPerSide + 2;
    layout.chunkOriginMeters = chunkHeader.xy;
    layout.spacingMeters = chunkHeader.z / float(cellsPerChunkSide);
    layout.planetRadiusMeters = max(uniforms.eyeMetersAndRadius.w, 1.0);

    const uint finerEdges = coarseEdges >> 4u;
    const SurfaceRoofVertex roofVertex = readSurfaceRoofVertex(vertexIdentifier, cellsPerChunkSide, finerEdges);
    const float2 chartMeters = layout.chunkOriginMeters + roofVertex.grid * layout.spacingMeters;
    const int2 gridCorner = int2(roofVertex.grid);
    const bool regularCorner = all(float2(gridCorner) == roofVertex.grid);
    const bool onFinerEdgeBorder = regularCorner &&
        ((gridCorner.x == 0 && (finerEdges & 1u) != 0u) ||
         (gridCorner.x == cellsPerChunkSide && (finerEdges & 2u) != 0u) ||
         (gridCorner.y == 0 && (finerEdges & 4u) != 0u) ||
         (gridCorner.y == cellsPerChunkSide && (finerEdges & 8u) != 0u));
    const float2 observerChartMeters =
        float2(uniforms.chartEastWorldAndReserved.w, uniforms.chartSouthWorldAndReserved.w);
    const float morphFactor = onFinerEdgeBorder
        ? 0.0
        : evaluateSurfaceChunkMorphFactor(
              chartMeters, chunkHeader.z, observerChartMeters, uniforms.chartUpWorldAndReserved.w,
              uniforms.enableHeightfieldGeomorphing > 0.5);
    int2 firstCorner;
    int2 secondCorner;
    const bool stitchRequired =
        resolveHeightfieldStitchCorners(roofVertex, cellsPerChunkSide, coarseEdges, firstCorner, secondCorner);
    if (stitchRequired) {
        const float normalWeight = regularCorner ? 1.0 : 0.0;
        const WaterSurfaceCornerSample firstSample = sampleWaterCorner(firstCorner, layout, normalWeight);
        const WaterSurfaceCornerSample secondSample = sampleWaterCorner(secondCorner, layout, normalWeight);
        return buildWaterVertexOutput(
            0.5 * (projectWaterSurfaceClip(firstSample.chartPointMeters) +
                   projectWaterSurfaceClip(secondSample.chartPointMeters)),
            normalize(firstSample.surfaceNormalChart + secondSample.surfaceNormalChart),
            0.5 * (firstSample.chartPointMeters + secondSample.chartPointMeters), chartMeters,
            0.5 * (firstSample.elevationMeters + secondSample.elevationMeters), layout.planetRadiusMeters,
            0.5 * (firstSample.waterAttributes + secondSample.waterAttributes),
            0.5 * (firstSample.localWaveExposureAndVelocityChart + secondSample.localWaveExposureAndVelocityChart));
    }
    if (morphFactor > 1.0e-4 && resolveOddGridMorphCorners(gridCorner, firstCorner, secondCorner)) {
        const WaterSurfaceCornerSample firstSample = sampleWaterCorner(firstCorner, layout, 1.0);
        const WaterSurfaceCornerSample secondSample = sampleWaterCorner(secondCorner, layout, 1.0);
        const float4 coarseClip = 0.5 * (projectWaterSurfaceClip(firstSample.chartPointMeters) +
                                         projectWaterSurfaceClip(secondSample.chartPointMeters));
        const float3 coarseNormal = normalize(firstSample.surfaceNormalChart + secondSample.surfaceNormalChart);
        const float3 coarsePoint = 0.5 * (firstSample.chartPointMeters + secondSample.chartPointMeters);
        const float coarseElevation = 0.5 * (firstSample.elevationMeters + secondSample.elevationMeters);
        const float4 coarseAttributes = 0.5 * (firstSample.waterAttributes + secondSample.waterAttributes);
        const float3 coarseExposureVelocity =
            0.5 * (firstSample.localWaveExposureAndVelocityChart + secondSample.localWaveExposureAndVelocityChart);
        if (morphFactor >= 0.9999) {
            return buildWaterVertexOutput(coarseClip, coarseNormal, coarsePoint, chartMeters, coarseElevation,
                                          layout.planetRadiusMeters, coarseAttributes, coarseExposureVelocity);
        }
        const WaterSurfaceCornerSample fineSample = sampleWaterCorner(gridCorner, layout, 0.0);
        return buildWaterVertexOutput(
            lerp(projectWaterSurfaceClip(fineSample.chartPointMeters), coarseClip, morphFactor),
            normalize(lerp(fineSample.surfaceNormalChart, coarseNormal, morphFactor)),
            lerp(fineSample.chartPointMeters, coarsePoint, morphFactor), chartMeters,
            lerp(fineSample.elevationMeters, coarseElevation, morphFactor), layout.planetRadiusMeters,
            lerp(fineSample.waterAttributes, coarseAttributes, morphFactor),
            lerp(fineSample.localWaveExposureAndVelocityChart, coarseExposureVelocity, morphFactor));
    }
    const WaterSurfaceCornerSample cornerSample = sampleWaterCorner(gridCorner, layout, morphFactor);
    return buildWaterVertexOutput(
        projectWaterSurfaceClip(cornerSample.chartPointMeters), cornerSample.surfaceNormalChart,
        cornerSample.chartPointMeters, chartMeters, cornerSample.elevationMeters, layout.planetRadiusMeters,
        cornerSample.waterAttributes, cornerSample.localWaveExposureAndVelocityChart);
}
