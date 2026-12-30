#include "archetype-instances/ArchetypeInstanceCommon.slang"
#include "planet-surface/SurfaceNoisePrimitives.slang"
#include "visibility-buffer/VisibilityBarycentricCommon.slang"

#ifdef DERIVEAN_DXIL
Texture2D<uint2> visibilityPayloadTexture : register(t0, space0);
ByteAddressBuffer visibilityDepthBuffer : register(t1, space0);
ByteAddressBuffer visibilityDrawRecords : register(t2, space0);
ByteAddressBuffer instanceRecords : register(t3, space0);
ByteAddressBuffer baseMeshVertices : register(t4, space0);
ByteAddressBuffer baseMeshIndices : register(t5, space0);
RWStructuredBuffer<ResolvedSurfaceSample> resolvedSurfaceBuffer : register(u0, space1);
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame : register(b0, space2);
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b1, space2);
#else
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame;
ConstantBuffer<PlanetSurfaceUniforms> uniforms;
StructuredBuffer<uint> visibilityDepthBuffer;
StructuredBuffer<VisibilityDrawRecord> visibilityDrawRecords;
StructuredBuffer<float4> instanceRecords;
StructuredBuffer<float4> baseMeshVertices;
StructuredBuffer<uint> baseMeshIndices;
RWStructuredBuffer<ResolvedSurfaceSample> resolvedSurfaceBuffer;
Texture2D<uint2> visibilityPayloadTexture;
#endif

uint loadInstanceDepthBits(uint pixelLinearIndex) {
#ifdef DERIVEAN_DXIL
    return visibilityDepthBuffer.Load(pixelLinearIndex * 4u);
#else
    return visibilityDepthBuffer[pixelLinearIndex];
#endif
}

VisibilityDrawRecord loadInstanceDrawRecord(uint drawIdentifier) {
#ifdef DERIVEAN_DXIL
    return visibilityDrawRecords.Load<VisibilityDrawRecord>(drawIdentifier * 32u);
#else
    return visibilityDrawRecords[drawIdentifier];
#endif
}

float4 loadInstanceRecordWord(uint wordIndex) {
#ifdef DERIVEAN_DXIL
    return instanceRecords.Load<float4>(wordIndex * 16u);
#else
    return instanceRecords[wordIndex];
#endif
}

float4 loadInstanceBaseMeshWord(uint wordIndex) {
#ifdef DERIVEAN_DXIL
    return baseMeshVertices.Load<float4>(wordIndex * 16u);
#else
    return baseMeshVertices[wordIndex];
#endif
}

uint loadInstanceMeshIndex(uint indexOffset) {
    const uint wordIndex = indexOffset >> 1u;
#ifdef DERIVEAN_DXIL
    const uint packedWord = baseMeshIndices.Load(wordIndex * 4u);
#else
    const uint packedWord = baseMeshIndices[wordIndex];
#endif
    return unpackUint16FromPackedWord(packedWord, indexOffset);
}

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    VisibilityChannelPixelDispatch dispatch;
    if (!tryResolveVisibilityChannelPixel(threadIdentifier, cameraFrame, visibilityPayloadTexture,
                                          visibilityChannelArchetypeInstance, dispatch)) {
        return;
    }
    const uint pixelLinearIndex = dispatch.pixelLinearIndex;
    const uint depthBits = loadInstanceDepthBits(pixelLinearIndex);
    if (depthBits == 0u) {
        return;
    }
    const float linearViewDepthMeters = convertVisibilityDepthToLinearMeters(
        asfloat(depthBits), cameraFrame.viewLookAndNearPlaneMeters.w, cameraFrame.viewRightScaledAndFarPlaneMeters.w);

    const VisibilityDrawRecord drawRecord = loadInstanceDrawRecord(dispatch.payload.x & visibilityDrawIdentifierMask);
    const uint primitiveMask = (1u << archetypeInstancePrimitiveBitCount) - 1u;
    const uint primitiveIdentifier = dispatch.payload.y & primitiveMask;
    const uint instanceIndex = dispatch.payload.y >> archetypeInstancePrimitiveBitCount;
    const uint overrideCategoryCode = (drawRecord.channelAndCategoryCode >> 8u) & 0xFFu;
    const float2 observerChartMeters = float2(drawRecord.observerChartEastMeters, drawRecord.observerChartSouthMeters);

    const uint recordWordBase = 4u * instanceIndex;
    const float4 recordWord0 = loadInstanceRecordWord(recordWordBase);
    const float4 recordWord1 = loadInstanceRecordWord(recordWordBase + 1u);
    const float4 recordWord2 = loadInstanceRecordWord(recordWordBase + 2u);
    const float4 recordWord3 = loadInstanceRecordWord(recordWordBase + 3u);

    const uint baseIndex = drawRecord.firstIndexOffset + 3u * primitiveIdentifier;
    const uint indexZero = loadInstanceMeshIndex(baseIndex);
    const uint indexOne = loadInstanceMeshIndex(baseIndex + 1u);
    const uint indexTwo = loadInstanceMeshIndex(baseIndex + 2u);

    const ArchetypeInstanceEvaluatedVertex vertexZero = evaluateArchetypeInstanceVertexTransform(
        uniforms, observerChartMeters, drawRecord.observerAltitudeMeters, overrideCategoryCode,
        recordWord0, recordWord1, recordWord2, recordWord3,
        loadInstanceBaseMeshWord(2u * indexZero), loadInstanceBaseMeshWord(2u * indexZero + 1u));
    const ArchetypeInstanceEvaluatedVertex vertexOne = evaluateArchetypeInstanceVertexTransform(
        uniforms, observerChartMeters, drawRecord.observerAltitudeMeters, overrideCategoryCode,
        recordWord0, recordWord1, recordWord2, recordWord3,
        loadInstanceBaseMeshWord(2u * indexOne), loadInstanceBaseMeshWord(2u * indexOne + 1u));
    const ArchetypeInstanceEvaluatedVertex vertexTwo = evaluateArchetypeInstanceVertexTransform(
        uniforms, observerChartMeters, drawRecord.observerAltitudeMeters, overrideCategoryCode,
        recordWord0, recordWord1, recordWord2, recordWord3,
        loadInstanceBaseMeshWord(2u * indexTwo), loadInstanceBaseMeshWord(2u * indexTwo + 1u));

    const VisibilityPixelRayFrame rayFrame = computeVisibilityPixelRayFrame(dispatch.pixelCoordinate, cameraFrame);
    const AnalyticalTriangleDifferentials differentials = evaluateAnalyticalTriangleBarycentrics(
        vertexZero.eyeRelativeVertexMeters, vertexOne.eyeRelativeVertexMeters, vertexTwo.eyeRelativeVertexMeters,
        rayFrame, linearViewDepthMeters);
    const float3 weights = differentials.barycentricWeights;

    const bool isVegetationTuft = vertexZero.categoryCode == 6u;
    float3 surfaceNormalUnit = normalize(
        vertexZero.worldCurvedNormal * weights.x + vertexOne.worldCurvedNormal * weights.y +
        vertexTwo.worldCurvedNormal * weights.z);
    if (isVegetationTuft && !differentials.isFrontFacing) {
        surfaceNormalUnit = -surfaceNormalUnit;
    }

    float3 localObjectPositionMeters;
    const float objectFootprintMeters = interpolateLocalObjectPositionAndFootprint(
        vertexZero.localObjectPositionMeters, vertexOne.localObjectPositionMeters, vertexTwo.localObjectPositionMeters,
        differentials, localObjectPositionMeters);

    const float4 thermalHeightAndOcclusion =
        vertexZero.thermalHeightAndOcclusion * weights.x + vertexOne.thermalHeightAndOcclusion * weights.y +
        vertexTwo.thermalHeightAndOcclusion * weights.z;
    const float vertexHeightFraction = saturate(thermalHeightAndOcclusion.y);
    const float localVertexOcclusion = saturate(thermalHeightAndOcclusion.z);

    const uint seedBits = vertexZero.deterministicSeed;
    const uint3 seedBaseCell = computeSeedLatticeBaseCell(seedBits);
    const float instanceToneShift = evaluateInstanceHashUnitFloat(seedBits, 0x45D9F3Bu) * 2.0 - 1.0;

    float3 resolvedAlbedoRgb = max(vertexZero.linearAlbedoAndRoughness.xyz, float3(0.0, 0.0, 0.0));
    float resolvedRoughness = clamp(vertexZero.linearAlbedoAndRoughness.w, 0.08, 0.98);
    float cavityAmbientOcclusion = 1.0;

    if (isVegetationTuft) {
        const float heightTintScale = lerp(0.66, 1.14, vertexHeightFraction);
        const float warmTipShift = 1.0 + 0.06 * instanceToneShift;
        resolvedAlbedoRgb =
            saturate(resolvedAlbedoRgb * heightTintScale * float3(warmTipShift, 1.0, 1.0 / warmTipShift));
        resolvedRoughness = clamp(lerp(resolvedRoughness, 0.72, 0.35), 0.38, 0.95);
        cavityAmbientOcclusion = lerp(0.55, 1.0, vertexHeightFraction);
    } else {
        const float coarseGrainWeight = 1.0 - smoothstep(0.08, 0.28, objectFootprintMeters);
        const float fineGrainWeight = 1.0 - smoothstep(0.015, 0.065, objectFootprintMeters);
        const float coarseGrain = coarseGrainWeight > 1.0e-3
            ? evaluateScalarValueNoiseThreeDimensional(seedBaseCell, localObjectPositionMeters * 5.0)
            : 0.0;
        const float fineGrain = fineGrainWeight > 1.0e-3
            ? evaluateScalarValueNoiseThreeDimensional(seedBaseCell + uint3(193u, 389u, 613u),
                                                       localObjectPositionMeters * 20.0)
            : 0.0;
        const float combinedGrain = 0.58 * coarseGrain * coarseGrainWeight + 0.42 * fineGrain * fineGrainWeight;
        const float albedoMultiplier = clamp(1.0 + 0.16 * combinedGrain + 0.07 * instanceToneShift, 0.76, 1.24);
        resolvedAlbedoRgb = saturate(resolvedAlbedoRgb * albedoMultiplier);
        resolvedRoughness = clamp(resolvedRoughness - 0.10 * combinedGrain, 0.12, 0.98);
        cavityAmbientOcclusion = clamp(0.86 + 0.14 * combinedGrain, 0.68, 1.0);
    }

    float emissionTemperatureKelvin = thermalHeightAndOcclusion.x;
    if (emissionTemperatureKelvin > 750.0) {
        emissionTemperatureKelvin *= lerp(1.0, 0.78, vertexHeightFraction);
    }

    ResolvedSurfaceSample sample;
    sample.word0 = uint4(
        packOctahedralUnitNormalSnorm16(surfaceNormalUnit),
        packHalf2Words(resolvedAlbedoRgb.xy),
        packHalf2Words(float2(resolvedAlbedoRgb.z, localVertexOcclusion)),
        packUnorm8x4Words(float4(resolvedRoughness, vertexHeightFraction, cavityAmbientOcclusion,
                                 isVegetationTuft ? 1.0 : 0.0)));
    sample.word1 = uint4(
        0u, 0u,
        f32tof16(clamp(emissionTemperatureKelvin, 0.0, 65000.0)) & 0xFFFFu,
        0u);
    sample.word2 = uint4(0u, 0u, (visibilityChannelArchetypeInstance & 0xFFu) << 24u, 0u);
    resolvedSurfaceBuffer[pixelLinearIndex] = sample;
}
