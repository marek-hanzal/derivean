#include "archetype-fluid/ArchetypeFluidCommon.slang"
#include "visibility-buffer/VisibilityBarycentricCommon.slang"

#ifdef DERIVEAN_DXIL
Texture2D<uint2> visibilityPayloadTexture : register(t0, space0);
ByteAddressBuffer visibilityDepthBuffer : register(t1, space0);
ByteAddressBuffer visibilityDrawRecords : register(t2, space0);
ByteAddressBuffer fluidVertices : register(t3, space0);
ByteAddressBuffer fluidIndices : register(t4, space0);
RWStructuredBuffer<ResolvedSurfaceSample> resolvedSurfaceBuffer : register(u0, space1);
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame : register(b0, space2);
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b1, space2);
#else
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame;
ConstantBuffer<PlanetSurfaceUniforms> uniforms;
StructuredBuffer<uint> visibilityDepthBuffer;
StructuredBuffer<VisibilityDrawRecord> visibilityDrawRecords;
StructuredBuffer<float4> fluidVertices;
StructuredBuffer<uint> fluidIndices;
RWStructuredBuffer<ResolvedSurfaceSample> resolvedSurfaceBuffer;
Texture2D<uint2> visibilityPayloadTexture;
#endif

uint loadOpaqueFluidDepthBits(uint pixelLinearIndex) {
#ifdef DERIVEAN_DXIL
    return visibilityDepthBuffer.Load(pixelLinearIndex * 4u);
#else
    return visibilityDepthBuffer[pixelLinearIndex];
#endif
}

VisibilityDrawRecord loadOpaqueFluidDrawRecord(uint drawIdentifier) {
#ifdef DERIVEAN_DXIL
    return visibilityDrawRecords.Load<VisibilityDrawRecord>(drawIdentifier * 32u);
#else
    return visibilityDrawRecords[drawIdentifier];
#endif
}

float4 loadOpaqueFluidVertexWord(uint wordIndex) {
#ifdef DERIVEAN_DXIL
    return fluidVertices.Load<float4>(wordIndex * 16u);
#else
    return fluidVertices[wordIndex];
#endif
}

uint loadOpaqueFluidIndex(uint indexOffset) {
    const uint wordIndex = indexOffset >> 1u;
#ifdef DERIVEAN_DXIL
    const uint packedWord = fluidIndices.Load(wordIndex * 4u);
#else
    const uint packedWord = fluidIndices[wordIndex];
#endif
    return unpackUint16FromPackedWord(packedWord, indexOffset);
}

ArchetypeFluidVertexOutput decodeOpaqueFluidResolveVertex(uint baseVertexOffset, uint localVertexIdentifier) {
    uint resolvedVertexIdentifier = localVertexIdentifier;
    float skirtDropMeters = 0.0;
    float4 chartPositionAndDepthMeters;
    if (localVertexIdentifier >= archetypeFluidSurfaceVertexCountPerTile) {
        const float skirtBottomElevationMeters =
            loadOpaqueFluidVertexWord(5u * (baseVertexOffset + localVertexIdentifier)).y;
        resolvedVertexIdentifier =
            resolveFluidSkirtTopVertexIdentifier(localVertexIdentifier - archetypeFluidSurfaceVertexCountPerTile);
        chartPositionAndDepthMeters = loadOpaqueFluidVertexWord(5u * (baseVertexOffset + resolvedVertexIdentifier));
        skirtDropMeters = max(chartPositionAndDepthMeters.y - skirtBottomElevationMeters, 0.0);
    } else {
        chartPositionAndDepthMeters = loadOpaqueFluidVertexWord(5u * (baseVertexOffset + resolvedVertexIdentifier));
    }
    const uint wordBase = 5u * (baseVertexOffset + resolvedVertexIdentifier);
    return buildArchetypeFluidVertexOutput(
        chartPositionAndDepthMeters,
        loadOpaqueFluidVertexWord(wordBase + 1u),
        loadOpaqueFluidVertexWord(wordBase + 2u),
        loadOpaqueFluidVertexWord(wordBase + 3u),
        loadOpaqueFluidVertexWord(wordBase + 4u),
        uniforms, skirtDropMeters);
}

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    VisibilityChannelPixelDispatch dispatch;
    if (!tryResolveVisibilityChannelPixel(threadIdentifier, cameraFrame, visibilityPayloadTexture,
                                          visibilityChannelOpaqueFluid, dispatch)) {
        return;
    }
    const uint pixelLinearIndex = dispatch.pixelLinearIndex;
    const uint depthBits = loadOpaqueFluidDepthBits(pixelLinearIndex);
    if (depthBits == 0u) {
        return;
    }
    const float linearViewDepthMeters = convertVisibilityDepthToLinearMeters(
        asfloat(depthBits), cameraFrame.viewLookAndNearPlaneMeters.w, cameraFrame.viewRightScaledAndFarPlaneMeters.w);

    const VisibilityDrawRecord drawRecord = loadOpaqueFluidDrawRecord(dispatch.payload.x & visibilityDrawIdentifierMask);
    const uint baseIndex = drawRecord.firstIndexOffset + 3u * dispatch.payload.y;
    const uint indexZero = loadOpaqueFluidIndex(baseIndex);
    const uint indexOne = loadOpaqueFluidIndex(baseIndex + 1u);
    const uint indexTwo = loadOpaqueFluidIndex(baseIndex + 2u);

    const ArchetypeFluidVertexOutput vertexZero =
        decodeOpaqueFluidResolveVertex(drawRecord.firstVertexOrInstanceOffset, indexZero);
    const ArchetypeFluidVertexOutput vertexOne =
        decodeOpaqueFluidResolveVertex(drawRecord.firstVertexOrInstanceOffset, indexOne);
    const ArchetypeFluidVertexOutput vertexTwo =
        decodeOpaqueFluidResolveVertex(drawRecord.firstVertexOrInstanceOffset, indexTwo);

    const VisibilityPixelRayFrame rayFrame = computeVisibilityPixelRayFrame(dispatch.pixelCoordinate, cameraFrame);
    const AnalyticalTriangleDifferentials differentials = evaluateAnalyticalTriangleBarycentrics(
        vertexZero.surfaceOffsetFromEyeMeters, vertexOne.surfaceOffsetFromEyeMeters,
        vertexTwo.surfaceOffsetFromEyeMeters, rayFrame, linearViewDepthMeters);
    const float3 weights = differentials.barycentricWeights;

    const float3 macroNormalUnit = normalize(
        vertexZero.worldCurvedNormal * weights.x + vertexOne.worldCurvedNormal * weights.y +
        vertexTwo.worldCurvedNormal * weights.z);
    const float4 fluidState =
        vertexZero.fluidStateChannels * weights.x + vertexOne.fluidStateChannels * weights.y +
        vertexTwo.fluidStateChannels * weights.z;
    const float coolingCrustSkinFraction = saturate(
        vertexZero.crustVelocityAndBedElevation.x * weights.x + vertexOne.crustVelocityAndBedElevation.x * weights.y +
        vertexTwo.crustVelocityAndBedElevation.x * weights.z);

    const float3 materialDerivativeX =
        vertexZero.materialCoordinatesMeters * differentials.barycentricDerivativeX.x +
        vertexOne.materialCoordinatesMeters * differentials.barycentricDerivativeX.y +
        vertexTwo.materialCoordinatesMeters * differentials.barycentricDerivativeX.z;
    const float3 materialDerivativeY =
        vertexZero.materialCoordinatesMeters * differentials.barycentricDerivativeY.x +
        vertexOne.materialCoordinatesMeters * differentials.barycentricDerivativeY.y +
        vertexTwo.materialCoordinatesMeters * differentials.barycentricDerivativeY.z;
    const float horizontalFootprintMeters =
        max(max(length(materialDerivativeX.xz), length(materialDerivativeY.xz)), 1.0e-3);
    const float minorFootprintMeters = max(min(length(materialDerivativeX), length(materialDerivativeY)), 1.0e-3);

    ResolvedSurfaceSample sample;
    sample.word0 = uint4(
        packOctahedralUnitNormalSnorm16(macroNormalUnit),
        0u, 0u,
        packUnorm8x4Words(float4(0.0, saturate(fluidState.z), saturate(fluidState.w), coolingCrustSkinFraction)));
    sample.word1 = uint4(
        packHalf2Words(float2(horizontalFootprintMeters, minorFootprintMeters)),
        0u,
        f32tof16(clamp(max(fluidState.y, 1.0), 1.0, 65000.0)) & 0xFFFFu,
        packHalf2Words(materialDerivativeX.xz));
    sample.word2 = uint4(
        0u, 0u, (visibilityChannelOpaqueFluid & 0xFFu) << 24u,
        packHalf2Words(materialDerivativeY.xz));
    resolvedSurfaceBuffer[pixelLinearIndex] = sample;
}
