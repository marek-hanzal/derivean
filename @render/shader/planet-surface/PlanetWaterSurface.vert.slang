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

struct UnpackedWaterAttributes {
    // x: breakingWhitecapFoamFraction, y: waterPresenceWeight, z: shorelineContactOcclusion, w: opticalDepthHintMeters.
    float4 waterAttributes;
    float localWaveExposure;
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

UnpackedWaterAttributes unpackWaterSurfaceAttributes(float packedWord) {
    const uint bits = asuint(packedWord);
    const float breakingWhitecapFoamFraction = float(bits & 255u) * (1.0 / 255.0);
    const float waterPresenceWeight = float((bits >> 8u) & 15u) * (1.0 / 15.0);
    const float shorelineContactOcclusion = float((bits >> 12u) & 31u) * (1.0 / 31.0);
    const float localWaveExposure = float((bits >> 17u) & 63u) * (1.0 / 63.0);
    const float normalizedDepth = float((bits >> 23u) & 63u) * (1.0 / 63.0);
    const float opticalDepthHintMeters = normalizedDepth * normalizedDepth * 256.0;
    UnpackedWaterAttributes unpacked;
    unpacked.waterAttributes = float4(
        breakingWhitecapFoamFraction, waterPresenceWeight, shorelineContactOcclusion, opticalDepthHintMeters);
    unpacked.localWaveExposure = localWaveExposure;
    return unpacked;
}

float unpackWaterSurfaceVelocityComponent7Bit(uint encoded) {
    const uint clampedCode = min(encoded & 127u, 126u);
    const float signedNormalized = float(int(clampedCode) - 63) / 63.0;
    return signedNormalized * abs(signedNormalized) * maximumWaterSurfaceVelocityMetersPerSecond;
}

float2 unpackWaterSurfaceVelocityChart(uint velocityBaseWord, uint vertexIndex) {
    const uint bits = asuint(loadWaterPackedScalar(velocityBaseWord, vertexIndex >> 1u));
    const uint bitShift = (vertexIndex & 1u) != 0u ? 14u : 0u;
    return float2(unpackWaterSurfaceVelocityComponent7Bit(bits >> bitShift),
                  unpackWaterSurfaceVelocityComponent7Bit(bits >> (bitShift + 7u)));
}

float samplePaddedWaterElevationMeters(int2 corner, uint elevationBaseWord, int paddedVerticesPerSide) {
    return loadWaterPackedScalar(elevationBaseWord, uint((corner.y + 1) * paddedVerticesPerSide + (corner.x + 1)));
}

// Symmetric central difference over the 19x19 padded pure water elevation grid matches
// SurfaceHeightfieldVertex.slang identically so 4 m -> 8 m and 32 m -> 64 m border normals remain crease-free.
float3 evaluateWaterCornerNormal(int2 corner, uint elevationBaseWord, int paddedVerticesPerSide,
    float2 chunkOriginMeters, float spacingMeters, float planetRadiusMeters) {
    const float westElevation =
        samplePaddedWaterElevationMeters(int2(corner.x - 1, corner.y), elevationBaseWord, paddedVerticesPerSide);
    const float eastElevation =
        samplePaddedWaterElevationMeters(int2(corner.x + 1, corner.y), elevationBaseWord, paddedVerticesPerSide);
    const float northElevation =
        samplePaddedWaterElevationMeters(int2(corner.x, corner.y - 1), elevationBaseWord, paddedVerticesPerSide);
    const float southElevation =
        samplePaddedWaterElevationMeters(int2(corner.x, corner.y + 1), elevationBaseWord, paddedVerticesPerSide);
    const float inverseTwoSpacing = 1.0 / (2.0 * spacingMeters);
    const float slopeEast = (eastElevation - westElevation) * inverseTwoSpacing;
    const float slopeSouth = (southElevation - northElevation) * inverseTwoSpacing;
    return computeSlopeNormalOnChart(chunkOriginMeters + float2(corner) * spacingMeters, slopeEast, slopeSouth,
                                     planetRadiusMeters);
}

WaterSurfaceCornerSample sampleWaterCorner(int2 corner, uint elevationBaseWord, uint attributeBaseWord,
    uint velocityBaseWord, int verticesPerSide, int paddedVerticesPerSide, float2 chunkOriginMeters,
    float spacingMeters, float planetRadiusMeters) {
    const float2 chartMeters = chunkOriginMeters + float2(corner) * spacingMeters;
    const uint attributeIndex = uint(corner.y * verticesPerSide + corner.x);
    const UnpackedWaterAttributes unpacked =
        unpackWaterSurfaceAttributes(loadWaterPackedScalar(attributeBaseWord, attributeIndex));
    const float2 velocityChart = unpackWaterSurfaceVelocityChart(velocityBaseWord, attributeIndex);
    WaterSurfaceCornerSample sample;
    sample.elevationMeters = samplePaddedWaterElevationMeters(corner, elevationBaseWord, paddedVerticesPerSide);
    sample.chartPointMeters = projectElevatedRoof(chartMeters, sample.elevationMeters, planetRadiusMeters);
    sample.surfaceNormalChart = evaluateWaterCornerNormal(
        corner, elevationBaseWord, paddedVerticesPerSide, chunkOriginMeters, spacingMeters, planetRadiusMeters);
    sample.waterAttributes = unpacked.waterAttributes;
    sample.localWaveExposureAndVelocityChart = float3(unpacked.localWaveExposure, velocityChart);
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

uint resolveWaterRecordWord(uint packedOffsetWords, uint recordWordStride, uint instanceIdentifier) {
    if ((packedOffsetWords & waterArenaIndirectionFlag) == 0u) {
        return packedOffsetWords + recordWordStride * instanceIdentifier;
    }
    const uint tableBaseWord = packedOffsetWords & ~waterArenaIndirectionFlag;
    const float4 packedEntry = loadWaterGeometryWord(tableBaseWord + (instanceIdentifier >> 2u));
    return asuint(packedEntry[instanceIdentifier & 3u]) & waterArenaWordOffsetMask;
}

[shader("vertex")]
PlanetWaterSurfaceVertexOutput vertexMain(uint vertexIdentifier : SV_VertexID, uint instanceIdentifier : SV_InstanceID) {
    const int cellsPerChunkSide = int(uniforms.localSunAndCellsPerSide.w);
    const int verticesPerSide = cellsPerChunkSide + 1;
    const int paddedVerticesPerSide = verticesPerSide + 2;
    const float planetRadiusMeters = max(uniforms.eyeMetersAndRadius.w, 1.0);

    const uint recordBaseWord =
        resolveWaterRecordWord(waterPassUniforms.waterGeometryOffsets.x, waterSurfaceChunkDrawWords, instanceIdentifier);
    const float4 chunkHeader = loadWaterGeometryWord(recordBaseWord);
    const uint coarseEdges = uint(chunkHeader.w);
    const float spacingMeters = chunkHeader.z / float(cellsPerChunkSide);
    const uint elevationBaseWord = recordBaseWord + waterSurfaceElevationOffsetWords;
    const uint attributeBaseWord = recordBaseWord + waterSurfaceAttributeOffsetWords;
    const uint velocityBaseWord = recordBaseWord + waterSurfaceVelocityOffsetWords;

    const SurfaceRoofVertex roofVertex = readSurfaceRoofVertex(vertexIdentifier, cellsPerChunkSide, coarseEdges >> 4u);
    const float2 chartMeters = chunkHeader.xy + roofVertex.grid * spacingMeters;
    int2 firstCorner;
    int2 secondCorner;
    if (resolveHeightfieldStitchCorners(roofVertex, cellsPerChunkSide, coarseEdges, firstCorner, secondCorner)) {
        const WaterSurfaceCornerSample firstSample = sampleWaterCorner(
            firstCorner, elevationBaseWord, attributeBaseWord, velocityBaseWord, verticesPerSide,
            paddedVerticesPerSide, chunkHeader.xy, spacingMeters, planetRadiusMeters);
        const WaterSurfaceCornerSample secondSample = sampleWaterCorner(
            secondCorner, elevationBaseWord, attributeBaseWord, velocityBaseWord, verticesPerSide,
            paddedVerticesPerSide, chunkHeader.xy, spacingMeters, planetRadiusMeters);
        return buildWaterVertexOutput(
            0.5 * (projectWaterSurfaceClip(firstSample.chartPointMeters) +
                   projectWaterSurfaceClip(secondSample.chartPointMeters)),
            normalize(firstSample.surfaceNormalChart + secondSample.surfaceNormalChart),
            0.5 * (firstSample.chartPointMeters + secondSample.chartPointMeters), chartMeters,
            0.5 * (firstSample.elevationMeters + secondSample.elevationMeters), planetRadiusMeters,
            0.5 * (firstSample.waterAttributes + secondSample.waterAttributes),
            0.5 * (firstSample.localWaveExposureAndVelocityChart + secondSample.localWaveExposureAndVelocityChart));
    }

    const WaterSurfaceCornerSample cornerSample = sampleWaterCorner(
        firstCorner, elevationBaseWord, attributeBaseWord, velocityBaseWord, verticesPerSide, paddedVerticesPerSide,
        chunkHeader.xy, spacingMeters, planetRadiusMeters);
    return buildWaterVertexOutput(
        projectWaterSurfaceClip(cornerSample.chartPointMeters), cornerSample.surfaceNormalChart,
        cornerSample.chartPointMeters, chartMeters, cornerSample.elevationMeters, planetRadiusMeters,
        cornerSample.waterAttributes, cornerSample.localWaveExposureAndVelocityChart);
}
