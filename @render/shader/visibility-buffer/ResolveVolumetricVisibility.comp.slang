#include "visibility-buffer/ResolveTerrainSurfaceCommon.slang"

#ifdef DERIVEAN_DXIL
Texture2D<uint2> visibilityPayloadTexture : register(t0, space0);
ByteAddressBuffer visibilityDepthBuffer : register(t1, space0);
ByteAddressBuffer visibilityDrawRecords : register(t2, space0);
ByteAddressBuffer volumetricVertices : register(t3, space0);
ByteAddressBuffer volumetricIndices : register(t4, space0);
RWStructuredBuffer<ResolvedSurfaceSample> resolvedSurfaceBuffer : register(u0, space1);
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame : register(b0, space2);
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b1, space2);
#else
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame;
ConstantBuffer<PlanetSurfaceUniforms> uniforms;
StructuredBuffer<uint> visibilityDepthBuffer;
StructuredBuffer<VisibilityDrawRecord> visibilityDrawRecords;
StructuredBuffer<float4> volumetricVertices;
StructuredBuffer<uint> volumetricIndices;
RWStructuredBuffer<ResolvedSurfaceSample> resolvedSurfaceBuffer;
Texture2D<uint2> visibilityPayloadTexture;
#endif

uint loadVolumetricDepthBits(uint pixelLinearIndex) {
#ifdef DERIVEAN_DXIL
    return visibilityDepthBuffer.Load(pixelLinearIndex * 4u);
#else
    return visibilityDepthBuffer[pixelLinearIndex];
#endif
}

VisibilityDrawRecord loadVolumetricDrawRecord(uint drawIdentifier) {
#ifdef DERIVEAN_DXIL
    return visibilityDrawRecords.Load<VisibilityDrawRecord>(drawIdentifier * 32u);
#else
    return visibilityDrawRecords[drawIdentifier];
#endif
}

float4 loadVolumetricVertexWord(uint wordIndex) {
#ifdef DERIVEAN_DXIL
    return volumetricVertices.Load<float4>(wordIndex * 16u);
#else
    return volumetricVertices[wordIndex];
#endif
}

uint loadVolumetricTriangleIndex(uint indexOffset) {
    const uint wordIndex = indexOffset >> 1u;
#ifdef DERIVEAN_DXIL
    const uint packedWord = volumetricIndices.Load(wordIndex * 4u);
#else
    const uint packedWord = volumetricIndices[wordIndex];
#endif
    return unpackUint16FromPackedWord(packedWord, indexOffset);
}

DecodedTerrainResolveVertex decodeVolumetricResolveVertex(VisibilityDrawRecord drawRecord, uint localVertexIdentifier) {
    const uint vertexIndex = drawRecord.firstVertexOrInstanceOffset + localVertexIdentifier;
    const uint wordBase = 3u * vertexIndex;
    const float4 positionAndPackedMaterial = loadVolumetricVertexWord(wordBase);
    const float4 octahedralNormalAndThermalAlbedo = loadVolumetricVertexWord(wordBase + 1u);
    const float4 stratigraphicAndFractureAttributes = loadVolumetricVertexWord(wordBase + 2u);

    const float2 chartMeters = positionAndPackedMaterial.xz;
    float elevationMeters = positionAndPackedMaterial.y;
    float3 unitNormalChart = decodeOctahedralChartUnitNormal(octahedralNormalAndThermalAlbedo.xy);
    if (uniforms.solarIrradianceAndLightingOptions.y > 0.0) {
        const float2 observerChartMeters =
            float2(uniforms.chartEastWorldAndReserved.w, uniforms.chartSouthWorldAndReserved.w);
        const float observerAltitudeMeters = max(uniforms.chartUpWorldAndReserved.w, 0.0);
        const float2 horizontalDeltaMeters = chartMeters - observerChartMeters;
        const float observerDistanceMeters =
            sqrt(dot(horizontalDeltaMeters, horizontalDeltaMeters) + observerAltitudeMeters * observerAltitudeMeters);
        applyMoltenCrustVerticalHeave(uniforms, chartMeters, observerDistanceMeters,
                                      octahedralNormalAndThermalAlbedo.z, elevationMeters, unitNormalChart);
    }

    return buildDecodedTerrainResolveVertex(
        uniforms, chartMeters, elevationMeters, unitNormalChart, asuint(positionAndPackedMaterial.w),
        octahedralNormalAndThermalAlbedo.z, octahedralNormalAndThermalAlbedo.w,
        stratigraphicAndFractureAttributes.x, stratigraphicAndFractureAttributes.y);
}

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    VisibilityChannelPixelDispatch dispatch;
    if (!tryResolveVisibilityChannelPixel(threadIdentifier, cameraFrame, visibilityPayloadTexture,
                                          visibilityChannelVolumetricTerrain, dispatch)) {
        return;
    }
    const uint depthBits = loadVolumetricDepthBits(dispatch.pixelLinearIndex);
    if (depthBits == 0u) {
        return;
    }
    const float linearViewDepthMeters = convertVisibilityDepthToLinearMeters(
        asfloat(depthBits), cameraFrame.viewLookAndNearPlaneMeters.w, cameraFrame.viewRightScaledAndFarPlaneMeters.w);

    const VisibilityDrawRecord drawRecord = loadVolumetricDrawRecord(dispatch.payload.x & visibilityDrawIdentifierMask);
    const uint baseIndex = drawRecord.firstIndexOffset + 3u * dispatch.payload.y;
    const uint indexZero = loadVolumetricTriangleIndex(baseIndex);
    const uint indexOne = loadVolumetricTriangleIndex(baseIndex + 1u);
    const uint indexTwo = loadVolumetricTriangleIndex(baseIndex + 2u);

    const VisibilityPixelRayFrame rayFrame = computeVisibilityPixelRayFrame(dispatch.pixelCoordinate, cameraFrame);
    resolvedSurfaceBuffer[dispatch.pixelLinearIndex] = resolveTerrainTriangleSample(
        visibilityChannelVolumetricTerrain,
        decodeVolumetricResolveVertex(drawRecord, indexZero),
        decodeVolumetricResolveVertex(drawRecord, indexOne),
        decodeVolumetricResolveVertex(drawRecord, indexTwo),
        rayFrame, linearViewDepthMeters, uniforms);
}
