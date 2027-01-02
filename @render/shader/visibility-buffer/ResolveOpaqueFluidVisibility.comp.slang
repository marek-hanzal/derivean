// Analytical Visibility Buffer Channel 4 compute resolve for GPU Opaque Fluid Meshlets (3 readonly storage buffers,
// ZERO ddx/ddy): reads meshletIndex directly from payload.x and resolves consolidated sea-ice samples.
#include "gpu-fluid/GpuFluidCommon.slang"
#include "gpu-fluid/GpuFluidMeshletShared.slang"
#include "visibility-buffer/VisibilityBarycentricCommon.slang"

#ifdef DERIVEAN_DXIL
Texture2D<uint2> visibilityPayloadTexture : register(t0, space0);
ByteAddressBuffer visibilityDepthBuffer : register(t1, space0);
ByteAddressBuffer fluidMeshletVertices : register(t2, space0);
ByteAddressBuffer meshletLocalIndices : register(t3, space0);
RWStructuredBuffer<ResolvedSurfaceSample> resolvedSurfaceBuffer : register(u0, space1);
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame : register(b0, space2);
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b1, space2);
#else
[[vk::binding(0, 2)]] ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame;
[[vk::binding(1, 2)]] ConstantBuffer<PlanetSurfaceUniforms> uniforms;
[[vk::binding(1, 0)]] StructuredBuffer<uint> visibilityDepthBuffer;
[[vk::binding(2, 0)]] StructuredBuffer<GpuFluidMeshletVertex> fluidMeshletVertices;
[[vk::binding(3, 0)]] StructuredBuffer<uint> meshletLocalIndices;
[[vk::binding(0, 1)]] RWStructuredBuffer<ResolvedSurfaceSample> resolvedSurfaceBuffer;
[[vk::binding(0, 0)]] Texture2D<uint2> visibilityPayloadTexture;
#endif

uint loadOpaqueFluidDepthBits(uint pixelLinearIndex) {
#ifdef DERIVEAN_DXIL
    return visibilityDepthBuffer.Load(pixelLinearIndex * 4u);
#else
    return visibilityDepthBuffer[pixelLinearIndex];
#endif
}

GpuFluidMeshletVertex loadOpaqueFluidResolveVertex(uint linearVertexIndex) {
#ifdef DERIVEAN_DXIL
    return fluidMeshletVertices.Load<GpuFluidMeshletVertex>(linearVertexIndex * gpuFluidMeshletVertexByteStride);
#else
    return fluidMeshletVertices[linearVertexIndex];
#endif
}

uint loadOpaqueFluidLocalIndex(uint indexOffset) {
    const uint wordIndex = indexOffset >> 1u;
#ifdef DERIVEAN_DXIL
    const uint packedWord = meshletLocalIndices.Load(wordIndex * 4u);
#else
    const uint packedWord = meshletLocalIndices[wordIndex];
#endif
    return unpackUint16FromPackedWord(packedWord, indexOffset);
}

ArchetypeFluidVertexOutput decodeOpaqueFluidResolveVertex(uint baseVertexOffset, uint localVertexIdentifier) {
    const GpuFluidMeshletVertex vertex = loadOpaqueFluidResolveVertex(baseVertexOffset + localVertexIdentifier);
    float4 chartNormalAndTemperatureKelvin;
    float4 meltIcePresenceAndVelocity;
    float4 opticalAbsorptionAndCrustSkin;
    float4 oceanWaveStateAndDirectionChart;
    unpackGpuFluidMeshletVertexAttributes(vertex, chartNormalAndTemperatureKelvin, meltIcePresenceAndVelocity,
                                          opticalAbsorptionAndCrustSkin, oceanWaveStateAndDirectionChart);
    return buildArchetypeFluidVertexOutput(
        vertex.chartPositionAndDepthMeters,
        chartNormalAndTemperatureKelvin,
        meltIcePresenceAndVelocity,
        opticalAbsorptionAndCrustSkin,
        oceanWaveStateAndDirectionChart,
        uniforms, 0.0);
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

    const uint meshletIndex = dispatch.payload.x & visibilityDrawIdentifierMask;
    const uint localTriangleIndex = min(dispatch.payload.y, gpuTerrainMeshletTotalTriangleCount - 1u);
    const uint baseIndex = localTriangleIndex * 3u;
    const uint indexZero = loadOpaqueFluidLocalIndex(baseIndex);
    const uint indexOne = loadOpaqueFluidLocalIndex(baseIndex + 1u);
    const uint indexTwo = loadOpaqueFluidLocalIndex(baseIndex + 2u);

    const uint baseVertex = meshletIndex * gpuTerrainMeshletTotalVertexCount;
    const ArchetypeFluidVertexOutput vertexZero = decodeOpaqueFluidResolveVertex(baseVertex, indexZero);
    const ArchetypeFluidVertexOutput vertexOne = decodeOpaqueFluidResolveVertex(baseVertex, indexOne);
    const ArchetypeFluidVertexOutput vertexTwo = decodeOpaqueFluidResolveVertex(baseVertex, indexTwo);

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
        0u,
        packUnorm8x4Words(float4(0.0, saturate(fluidState.z), saturate(fluidState.w), coolingCrustSkinFraction)),
        packResolvedSampleTemperatureAndChannel(max(fluidState.y, 1.0), 0.0, false, visibilityChannelOpaqueFluid));
    sample.word1 = uint4(
        packHalf2Words(float2(horizontalFootprintMeters, minorFootprintMeters)),
        packHalf2Words(materialDerivativeX.xz),
        packHalf2Words(materialDerivativeY.xz),
        0u);
    resolvedSurfaceBuffer[pixelLinearIndex] = sample;
}
