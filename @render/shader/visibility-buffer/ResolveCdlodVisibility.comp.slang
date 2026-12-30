#include "visibility-buffer/ResolveTerrainSurfaceCommon.slang"

#ifdef DERIVEAN_DXIL
Texture2D<uint2> visibilityPayloadTexture : register(t0, space0);
ByteAddressBuffer visibilityDepthBuffer : register(t1, space0);
ByteAddressBuffer visibilityDrawRecords : register(t2, space0);
ByteAddressBuffer cdlodVertices : register(t3, space0);
ByteAddressBuffer cdlodIndices : register(t4, space0);
RWStructuredBuffer<ResolvedSurfaceSample> resolvedSurfaceBuffer : register(u0, space1);
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame : register(b0, space2);
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b1, space2);
#else
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame;
ConstantBuffer<PlanetSurfaceUniforms> uniforms;
StructuredBuffer<uint> visibilityDepthBuffer;
StructuredBuffer<VisibilityDrawRecord> visibilityDrawRecords;
StructuredBuffer<float4> cdlodVertices;
StructuredBuffer<uint> cdlodIndices;
RWStructuredBuffer<ResolvedSurfaceSample> resolvedSurfaceBuffer;
Texture2D<uint2> visibilityPayloadTexture;
#endif

uint loadCdlodDepthBits(uint pixelLinearIndex) {
#ifdef DERIVEAN_DXIL
    return visibilityDepthBuffer.Load(pixelLinearIndex * 4u);
#else
    return visibilityDepthBuffer[pixelLinearIndex];
#endif
}

VisibilityDrawRecord loadCdlodDrawRecord(uint drawIdentifier) {
#ifdef DERIVEAN_DXIL
    return visibilityDrawRecords.Load<VisibilityDrawRecord>(drawIdentifier * 32u);
#else
    return visibilityDrawRecords[drawIdentifier];
#endif
}

float4 loadCdlodVertexWord(uint wordIndex) {
#ifdef DERIVEAN_DXIL
    return cdlodVertices.Load<float4>(wordIndex * 16u);
#else
    return cdlodVertices[wordIndex];
#endif
}

uint loadCdlodTriangleIndex(uint indexOffset) {
    const uint wordIndex = indexOffset >> 1u;
#ifdef DERIVEAN_DXIL
    const uint packedWord = cdlodIndices.Load(wordIndex * 4u);
#else
    const uint packedWord = cdlodIndices[wordIndex];
#endif
    return unpackUint16FromPackedWord(packedWord, indexOffset);
}

DecodedTerrainResolveVertex decodeCdlodResolveVertex(VisibilityDrawRecord drawRecord, uint localVertexIdentifier) {
    const uint vertexIndex = drawRecord.firstVertexOrInstanceOffset + localVertexIdentifier;
    const uint wordBase = 3u * vertexIndex;
    const float4 positionAndCoarseElevation = loadCdlodVertexWord(wordBase);
    const float4 fineAndCoarseOctahedralNormals = loadCdlodVertexWord(wordBase + 1u);
    const float4 packedMatterThermalAndAlbedo = loadCdlodVertexWord(wordBase + 2u);

    const float2 chartMeters = positionAndCoarseElevation.xz;
    const float2 horizontalDeltaMeters =
        chartMeters - float2(drawRecord.observerChartEastMeters, drawRecord.observerChartSouthMeters);
    const float altitudeMeters = max(drawRecord.observerAltitudeMeters, 0.0);
    const float morphDistanceMeters =
        sqrt(dot(horizontalDeltaMeters, horizontalDeltaMeters) + altitudeMeters * altitudeMeters);
    const float morphSpanMeters = max(drawRecord.morphEndDistanceMeters - drawRecord.morphStartDistanceMeters, 1.0);
    const float morphWeight = saturate((morphDistanceMeters - drawRecord.morphStartDistanceMeters) / morphSpanMeters);

    float elevationMeters = lerp(positionAndCoarseElevation.y, positionAndCoarseElevation.w, morphWeight);
    const float3 fineUnitNormalChart = decodeOctahedralChartUnitNormal(fineAndCoarseOctahedralNormals.xy);
    const float3 coarseUnitNormalChart = decodeOctahedralChartUnitNormal(fineAndCoarseOctahedralNormals.zw);
    float3 unitNormalChart = normalize(lerp(fineUnitNormalChart, coarseUnitNormalChart, morphWeight));

    applyMoltenCrustVerticalHeave(uniforms, chartMeters, morphDistanceMeters, packedMatterThermalAndAlbedo.y,
                                  elevationMeters, unitNormalChart);

    return buildDecodedTerrainResolveVertex(
        uniforms, chartMeters, elevationMeters, unitNormalChart, asuint(packedMatterThermalAndAlbedo.x),
        packedMatterThermalAndAlbedo.y, packedMatterThermalAndAlbedo.z, packedMatterThermalAndAlbedo.w, 0.0);
}

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    VisibilityChannelPixelDispatch dispatch;
    if (!tryResolveVisibilityChannelPixel(threadIdentifier, cameraFrame, visibilityPayloadTexture,
                                          visibilityChannelCdlodTerrain, dispatch)) {
        return;
    }
    const uint depthBits = loadCdlodDepthBits(dispatch.pixelLinearIndex);
    if (depthBits == 0u) {
        return;
    }
    const float linearViewDepthMeters = convertVisibilityDepthToLinearMeters(
        asfloat(depthBits), cameraFrame.viewLookAndNearPlaneMeters.w, cameraFrame.viewRightScaledAndFarPlaneMeters.w);

    const VisibilityDrawRecord drawRecord = loadCdlodDrawRecord(dispatch.payload.x & visibilityDrawIdentifierMask);
    const uint baseIndex = drawRecord.firstIndexOffset + 3u * dispatch.payload.y;
    const uint indexZero = loadCdlodTriangleIndex(baseIndex);
    const uint indexOne = loadCdlodTriangleIndex(baseIndex + 1u);
    const uint indexTwo = loadCdlodTriangleIndex(baseIndex + 2u);

    const VisibilityPixelRayFrame rayFrame = computeVisibilityPixelRayFrame(dispatch.pixelCoordinate, cameraFrame);
    resolvedSurfaceBuffer[dispatch.pixelLinearIndex] = resolveTerrainTriangleSample(
        visibilityChannelCdlodTerrain,
        decodeCdlodResolveVertex(drawRecord, indexZero),
        decodeCdlodResolveVertex(drawRecord, indexOne),
        decodeCdlodResolveVertex(drawRecord, indexTwo),
        rayFrame, linearViewDepthMeters, uniforms);
}
