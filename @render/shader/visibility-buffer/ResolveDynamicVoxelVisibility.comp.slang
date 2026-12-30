#include "planet-surface/DynamicSurfaceVoxelCommon.slang"
#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "planet-surface/SurfaceNoisePrimitives.slang"
#include "visibility-buffer/VisibilityBarycentricCommon.slang"

#ifdef DERIVEAN_DXIL
Texture2D<uint2> visibilityPayloadTexture : register(t0, space0);
ByteAddressBuffer visibilityDepthBuffer : register(t1, space0);
ByteAddressBuffer visibilityDrawRecords : register(t2, space0);
ByteAddressBuffer dynamicVoxels : register(t3, space0);
ByteAddressBuffer boulderVertices : register(t4, space0);
ByteAddressBuffer boulderIndices : register(t5, space0);
RWStructuredBuffer<ResolvedSurfaceSample> resolvedSurfaceBuffer : register(u0, space1);
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame : register(b0, space2);
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b1, space2);
#else
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame;
ConstantBuffer<PlanetSurfaceUniforms> uniforms;
StructuredBuffer<uint> visibilityDepthBuffer;
StructuredBuffer<VisibilityDrawRecord> visibilityDrawRecords;
StructuredBuffer<float4> dynamicVoxels;
StructuredBuffer<float4> boulderVertices;
StructuredBuffer<uint> boulderIndices;
RWStructuredBuffer<ResolvedSurfaceSample> resolvedSurfaceBuffer;
Texture2D<uint2> visibilityPayloadTexture;
#endif

uint loadDynamicVoxelDepthBits(uint pixelLinearIndex) {
#ifdef DERIVEAN_DXIL
    return visibilityDepthBuffer.Load(pixelLinearIndex * 4u);
#else
    return visibilityDepthBuffer[pixelLinearIndex];
#endif
}

VisibilityDrawRecord loadDynamicVoxelDrawRecord(uint drawIdentifier) {
#ifdef DERIVEAN_DXIL
    return visibilityDrawRecords.Load<VisibilityDrawRecord>(drawIdentifier * 32u);
#else
    return visibilityDrawRecords[drawIdentifier];
#endif
}

float4 loadDynamicVoxelRecordWord(uint wordIndex) {
#ifdef DERIVEAN_DXIL
    return dynamicVoxels.Load<float4>(wordIndex * 16u);
#else
    return dynamicVoxels[wordIndex];
#endif
}

float4 loadDynamicBoulderVertexWord(uint wordIndex) {
#ifdef DERIVEAN_DXIL
    return boulderVertices.Load<float4>(wordIndex * 16u);
#else
    return boulderVertices[wordIndex];
#endif
}

uint loadDynamicBoulderIndex(uint indexOffset) {
    const uint wordIndex = indexOffset >> 1u;
#ifdef DERIVEAN_DXIL
    const uint packedWord = boulderIndices.Load(wordIndex * 4u);
#else
    const uint packedWord = boulderIndices[wordIndex];
#endif
    return unpackUint16FromPackedWord(packedWord, indexOffset);
}

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    VisibilityChannelPixelDispatch dispatch;
    if (!tryResolveVisibilityChannelPixel(threadIdentifier, cameraFrame, visibilityPayloadTexture,
                                          visibilityChannelDynamicSurfaceVoxel, dispatch)) {
        return;
    }
    const uint pixelLinearIndex = dispatch.pixelLinearIndex;
    const uint depthBits = loadDynamicVoxelDepthBits(pixelLinearIndex);
    if (depthBits == 0u) {
        return;
    }
    const float linearViewDepthMeters = convertVisibilityDepthToLinearMeters(
        asfloat(depthBits), cameraFrame.viewLookAndNearPlaneMeters.w, cameraFrame.viewRightScaledAndFarPlaneMeters.w);

    const VisibilityDrawRecord drawRecord = loadDynamicVoxelDrawRecord(dispatch.payload.x & visibilityDrawIdentifierMask);
    const uint primitiveMask = (1u << dynamicVoxelPrimitiveBitCount) - 1u;
    const uint primitiveIdentifier = dispatch.payload.y & primitiveMask;
    const uint instanceIndex = dispatch.payload.y >> dynamicVoxelPrimitiveBitCount;

    const uint recordWordBase = 4u * instanceIndex;
    const float4 recordWord0 = loadDynamicVoxelRecordWord(recordWordBase);
    const float4 recordWord1 = loadDynamicVoxelRecordWord(recordWordBase + 1u);
    const float4 recordWord2 = loadDynamicVoxelRecordWord(recordWordBase + 2u);
    const float4 recordWord3 = loadDynamicVoxelRecordWord(recordWordBase + 3u);

    const uint baseIndex = drawRecord.firstIndexOffset + 3u * primitiveIdentifier;
    const uint indexZero = loadDynamicBoulderIndex(baseIndex);
    const uint indexOne = loadDynamicBoulderIndex(baseIndex + 1u);
    const uint indexTwo = loadDynamicBoulderIndex(baseIndex + 2u);

    const DynamicSurfaceVoxelEvaluatedVertex vertexZero = evaluateDynamicVoxelVertexTransform(
        recordWord0, recordWord1, recordWord2, recordWord3,
        loadDynamicBoulderVertexWord(2u * indexZero), loadDynamicBoulderVertexWord(2u * indexZero + 1u));
    const DynamicSurfaceVoxelEvaluatedVertex vertexOne = evaluateDynamicVoxelVertexTransform(
        recordWord0, recordWord1, recordWord2, recordWord3,
        loadDynamicBoulderVertexWord(2u * indexOne), loadDynamicBoulderVertexWord(2u * indexOne + 1u));
    const DynamicSurfaceVoxelEvaluatedVertex vertexTwo = evaluateDynamicVoxelVertexTransform(
        recordWord0, recordWord1, recordWord2, recordWord3,
        loadDynamicBoulderVertexWord(2u * indexTwo), loadDynamicBoulderVertexWord(2u * indexTwo + 1u));

    const VisibilityPixelRayFrame rayFrame = computeVisibilityPixelRayFrame(dispatch.pixelCoordinate, cameraFrame);
    const AnalyticalTriangleDifferentials differentials = evaluateAnalyticalTriangleBarycentrics(
        vertexZero.eyeRelativePositionMeters, vertexOne.eyeRelativePositionMeters, vertexTwo.eyeRelativePositionMeters,
        rayFrame, linearViewDepthMeters);
    const float3 weights = differentials.barycentricWeights;

    const float3 surfaceNormalUnit = normalize(
        vertexZero.rotatedNormalUnit * weights.x + vertexOne.rotatedNormalUnit * weights.y +
        vertexTwo.rotatedNormalUnit * weights.z);
    float3 localObjectPositionMeters;
    const float objectFootprintMeters = interpolateLocalObjectPositionAndFootprint(
        vertexZero.localObjectPositionMeters, vertexOne.localObjectPositionMeters, vertexTwo.localObjectPositionMeters,
        differentials, localObjectPositionMeters);

    const uint materialSeed = vertexZero.materialSeed;
    const uint3 seedBaseCell = computeSeedLatticeBaseCell(materialSeed);
    const float coarseGrainWeight = 1.0 - smoothstep(0.08, 0.24, objectFootprintMeters);
    const float fineGrainWeight = 1.0 - smoothstep(0.018, 0.060, objectFootprintMeters);
    const float coarseGrainSample = coarseGrainWeight > 1.0e-3
        ? evaluateScalarValueNoiseThreeDimensional(seedBaseCell, localObjectPositionMeters * 4.5)
        : 0.0;
    const float fineGrainSample = fineGrainWeight > 1.0e-3
        ? evaluateScalarValueNoiseThreeDimensional(seedBaseCell + uint3(193u, 389u, 613u),
                                                   localObjectPositionMeters * 18.0)
        : 0.0;
    const float boulderToneSample = surfaceGrainHash(uint3(materialSeed, 47u, 131u)) * 2.0 - 1.0;
    const float combinedMineralGrain =
        0.55 * coarseGrainSample * coarseGrainWeight + 0.45 * fineGrainSample * fineGrainWeight;
    const float mineralAlbedoScale =
        clamp(1.0 + 0.18 * combinedMineralGrain + 0.06 * boulderToneSample, 0.78, 1.22);
    const float rockPerceptualRoughness = clamp(0.76 - 0.14 * combinedMineralGrain, 0.58, 0.90);
    const float3 rockAlbedo = vertexZero.matteAlbedo * mineralAlbedoScale;

    ResolvedSurfaceSample sample;
    sample.word0 = uint4(
        packOctahedralUnitNormalSnorm16(surfaceNormalUnit),
        packHalf2Words(rockAlbedo.xy),
        packHalf2Words(float2(rockAlbedo.z, 1.0)),
        packUnorm8x4Words(float4(rockPerceptualRoughness, 0.0, 1.0, 0.0)));
    sample.word1 = uint4(
        0u, 0u,
        f32tof16(clamp(vertexZero.temperatureKelvin, 0.0, 65000.0)) & 0xFFFFu,
        0u);
    sample.word2 = uint4(0u, 0u, (visibilityChannelDynamicSurfaceVoxel & 0xFFu) << 24u, 0u);
    resolvedSurfaceBuffer[pixelLinearIndex] = sample;
}
