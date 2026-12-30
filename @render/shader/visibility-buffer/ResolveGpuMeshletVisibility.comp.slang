// Analytical Visibility Buffer Channel 1 compute resolve for Band B/C GPU Terrain Meshlets (6 readonly storage
// buffers <= 8, ZERO screen-space ddx/ddy): reconstructs exact barycentric chart coordinates, smooth interpolated
// normals, analytical ray-cone footprint, and Rusinkiewicz curvature, then invokes the EXACT SAME single-source
// evaluateVolumeStackSurfaceSample(...) used by Band A Sparse SDF for 100.0% Band A <-> Band B optical parity!
#include "gpu-meshlets/GpuTerrainMeshletShared.slang"
#include "planet-surface/PlanetChartProjectionCommon.slang"
#include "sparse-sdf/SparseSdfClipmapSampling.slang"
#include "sparse-sdf/VolumeStackEvaluate.slang"
#include "visibility-buffer/VisibilityBarycentricCommon.slang"

#ifdef DERIVEAN_DXIL
Texture2D<uint2> visibilityPayloadTexture : register(t0, space0);
ByteAddressBuffer visibilityDepthBuffer : register(t1, space0);
ByteAddressBuffer meshletVertices : register(t2, space0);
ByteAddressBuffer meshletLocalIndices : register(t3, space0);
ByteAddressBuffer columnContextClipmap : register(t4, space0);
ByteAddressBuffer stackRecipes : register(t5, space0);
ByteAddressBuffer stratigraphyRecords : register(t6, space0);
RWStructuredBuffer<ResolvedSurfaceSample> resolvedSurfaceBuffer : register(u0, space1);
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame : register(b0, space2);
ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms : register(b1, space2);
ConstantBuffer<SparseSdfGridUniforms> gridUniforms : register(b2, space2);
#else
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame;
ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms;
ConstantBuffer<SparseSdfGridUniforms> gridUniforms;
StructuredBuffer<uint> visibilityDepthBuffer;
StructuredBuffer<GpuTerrainMeshletVertex> meshletVertices;
StructuredBuffer<uint> meshletLocalIndices;
StructuredBuffer<GpuColumnContextCell> columnContextClipmap;
StructuredBuffer<GpuGeologicalStackRecipe> stackRecipes;
StructuredBuffer<GpuColumnStratigraphyRecord> stratigraphyRecords;
RWStructuredBuffer<ResolvedSurfaceSample> resolvedSurfaceBuffer;
Texture2D<uint2> visibilityPayloadTexture;
#endif

uint loadMeshletDepthBits(uint pixelLinearIndex) {
#ifdef DERIVEAN_DXIL
    return visibilityDepthBuffer.Load(pixelLinearIndex * 4u);
#else
    return visibilityDepthBuffer[pixelLinearIndex];
#endif
}

GpuTerrainMeshletVertex loadMeshletResolveVertex(uint linearVertexIndex) {
#ifdef DERIVEAN_DXIL
    return meshletVertices.Load<GpuTerrainMeshletVertex>(linearVertexIndex * 32u);
#else
    return meshletVertices[linearVertexIndex];
#endif
}

uint loadMeshletLocalIndex(uint indexOffset) {
    const uint wordIndex = indexOffset >> 1u;
#ifdef DERIVEAN_DXIL
    const uint packedWord = meshletLocalIndices.Load(wordIndex * 4u);
#else
    const uint packedWord = meshletLocalIndices[wordIndex];
#endif
    return unpackUint16FromPackedWord(packedWord, indexOffset);
}

GpuColumnContextCell loadMeshletResolveClipmapCell(uint cellIndex) {
#ifdef DERIVEAN_DXIL
    return columnContextClipmap.Load<GpuColumnContextCell>(cellIndex * sparseSdfColumnContextCellByteStride);
#else
    return columnContextClipmap[cellIndex];
#endif
}

GpuGeologicalStackRecipe loadMeshletResolveRecipe(uint index) {
#ifdef DERIVEAN_DXIL
    return stackRecipes.Load<GpuGeologicalStackRecipe>(index * 208u);
#else
    return stackRecipes[index];
#endif
}

GpuColumnStratigraphyRecord loadMeshletResolveStratigraphy(uint index) {
#ifdef DERIVEAN_DXIL
    return stratigraphyRecords.Load<GpuColumnStratigraphyRecord>(index * 528u);
#else
    return stratigraphyRecords[index];
#endif
}

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    VisibilityChannelPixelDispatch dispatch;
    if (!tryResolveVisibilityChannelPixel(threadIdentifier, cameraFrame, visibilityPayloadTexture,
                                          visibilityChannelCdlodTerrain, dispatch)) {
        return;
    }
    const uint pixelLinearIndex = dispatch.pixelLinearIndex;
    const uint depthBits = loadMeshletDepthBits(pixelLinearIndex);
    if (depthBits == 0u) {
        return;
    }
    const float linearViewDepthMeters = convertVisibilityDepthToLinearMeters(
        asfloat(depthBits), cameraFrame.viewLookAndNearPlaneMeters.w, cameraFrame.viewRightScaledAndFarPlaneMeters.w);

    const uint meshletIndex = dispatch.payload.x & visibilityDrawIdentifierMask;
    const uint localTriangleIndex = min(dispatch.payload.y, gpuTerrainMeshletTotalTriangleCount - 1u);
    const uint baseIndex = localTriangleIndex * 3u;
    const uint localIndex0 = loadMeshletLocalIndex(baseIndex + 0u);
    const uint localIndex1 = loadMeshletLocalIndex(baseIndex + 1u);
    const uint localIndex2 = loadMeshletLocalIndex(baseIndex + 2u);

    const uint baseVertex = meshletIndex * gpuTerrainMeshletTotalVertexCount;
    const GpuTerrainMeshletVertex vertex0 = loadMeshletResolveVertex(baseVertex + localIndex0);
    const GpuTerrainMeshletVertex vertex1 = loadMeshletResolveVertex(baseVertex + localIndex1);
    const GpuTerrainMeshletVertex vertex2 = loadMeshletResolveVertex(baseVertex + localIndex2);

    float3 outward0;
    float3 outward1;
    float3 outward2;
    const float3 eyeRelative0 = projectPlanetChartPointToEyeRelativeMeters(
        surfaceUniforms, vertex0.chartPositionAndSkirt.xz, vertex0.chartPositionAndSkirt.y, outward0);
    const float3 eyeRelative1 = projectPlanetChartPointToEyeRelativeMeters(
        surfaceUniforms, vertex1.chartPositionAndSkirt.xz, vertex1.chartPositionAndSkirt.y, outward1);
    const float3 eyeRelative2 = projectPlanetChartPointToEyeRelativeMeters(
        surfaceUniforms, vertex2.chartPositionAndSkirt.xz, vertex2.chartPositionAndSkirt.y, outward2);

    const VisibilityPixelRayFrame rayFrame = computeVisibilityPixelRayFrame(dispatch.pixelCoordinate, cameraFrame);
    const AnalyticalTriangleDifferentials differentials =
        evaluateAnalyticalTriangleBarycentrics(eyeRelative0, eyeRelative1, eyeRelative2, rayFrame, linearViewDepthMeters);
    const float3 weights = differentials.barycentricWeights;

    const float3 hitChartPointMeters =
        vertex0.chartPositionAndSkirt.xyz * weights.x +
        vertex1.chartPositionAndSkirt.xyz * weights.y +
        vertex2.chartPositionAndSkirt.xyz * weights.z;
    const float3 hitChartNormalRaw =
        vertex0.chartNormalAndSlope.xyz * weights.x +
        vertex1.chartNormalAndSlope.xyz * weights.y +
        vertex2.chartNormalAndSlope.xyz * weights.z;
    const float chartNormalLength = length(hitChartNormalRaw);
    const float3 hitChartNormalUnit =
        chartNormalLength > 1.0e-5 ? (hitChartNormalRaw / chartNormalLength) : float3(0.0, 1.0, 0.0);
    const float3 hitOutwardUnit = normalize(outward0 * weights.x + outward1 * weights.y + outward2 * weights.z);

    // Analytical Rusinkiewicz (2004) curvature from triangle normal derivatives (zero ddx/ddy quad bleeding).
    const float3 normalDerivativeX =
        vertex0.chartNormalAndSlope.xyz * differentials.barycentricDerivativeX.x +
        vertex1.chartNormalAndSlope.xyz * differentials.barycentricDerivativeX.y +
        vertex2.chartNormalAndSlope.xyz * differentials.barycentricDerivativeX.z;
    const float3 normalDerivativeY =
        vertex0.chartNormalAndSlope.xyz * differentials.barycentricDerivativeY.x +
        vertex1.chartNormalAndSlope.xyz * differentials.barycentricDerivativeY.y +
        vertex2.chartNormalAndSlope.xyz * differentials.barycentricDerivativeY.z;
    const float3 chartDerivativeX =
        vertex0.chartPositionAndSkirt.xyz * differentials.barycentricDerivativeX.x +
        vertex1.chartPositionAndSkirt.xyz * differentials.barycentricDerivativeX.y +
        vertex2.chartPositionAndSkirt.xyz * differentials.barycentricDerivativeX.z;
    const float3 chartDerivativeY =
        vertex0.chartPositionAndSkirt.xyz * differentials.barycentricDerivativeY.x +
        vertex1.chartPositionAndSkirt.xyz * differentials.barycentricDerivativeY.y +
        vertex2.chartPositionAndSkirt.xyz * differentials.barycentricDerivativeY.z;
    const float denominatorX = max(dot(chartDerivativeX, chartDerivativeX), 1.0e-4);
    const float denominatorY = max(dot(chartDerivativeY, chartDerivativeY), 1.0e-4);
    const float meanCurvature =
        0.5 * (dot(normalDerivativeX, chartDerivativeX) / denominatorX +
               dot(normalDerivativeY, chartDerivativeY) / denominatorY);
    const float eyeDistanceMeters = max(length(differentials.hitPositionEyeRelativeMeters), 1.0e-3);
    const float raySpreadPerMeter =
        max(length(rayFrame.rayDerivativeX), length(rayFrame.rayDerivativeY)) / max(length(rayFrame.centerRay), 1.0e-5);
    const float pixelConeRadiusMeters = max(eyeDistanceMeters * raySpreadPerMeter, 1.0e-3);
    const float analyticalScaledCurvature =
        clamp(-meanCurvature * clamp(pixelConeRadiusMeters * 2.5, 0.5, 14.0), -1.5, 1.5);

    const SparseSdfToroidalCornerQuery corners = resolveToroidalClipmapCorners(gridUniforms, hitChartPointMeters.xz);
    GpuColumnContextCell columnContext = blendColumnContextCells(
        loadMeshletResolveClipmapCell(corners.index00), loadMeshletResolveClipmapCell(corners.index10),
        loadMeshletResolveClipmapCell(corners.index01), loadMeshletResolveClipmapCell(corners.index11),
        corners.bilinearFraction);
    if (corners.coarseRingBlendWeight > 1.0e-4) {
        const SparseSdfToroidalCornerQuery coarseCorners = resolveToroidalClipmapCornersForExactRing(
            gridUniforms, hitChartPointMeters.xz, corners.ringIndex + 1u);
        const GpuColumnContextCell coarseContext = blendColumnContextCells(
            loadMeshletResolveClipmapCell(coarseCorners.index00), loadMeshletResolveClipmapCell(coarseCorners.index10),
            loadMeshletResolveClipmapCell(coarseCorners.index01), loadMeshletResolveClipmapCell(coarseCorners.index11),
            coarseCorners.bilinearFraction);
        columnContext = lerpColumnContextCells(columnContext, coarseContext, corners.coarseRingBlendWeight);
    }
    const uint packedMetadata = columnContext.packedMetadata;
    const GpuGeologicalStackRecipe recipe = loadMeshletResolveRecipe(packedMetadata & 0x3FFu);
    const GpuColumnStratigraphyRecord stratigraphyRecord =
        loadMeshletResolveStratigraphy((packedMetadata >> 10u) & 0x3FFu);

    const ResolvedSurfaceSample resolvedSample = evaluateVolumeStackSurfaceSample(
        surfaceUniforms, gridUniforms, hitChartPointMeters, hitChartNormalUnit, hitOutwardUnit, eyeDistanceMeters,
        pixelConeRadiusMeters, analyticalScaledCurvature, columnContext, recipe, stratigraphyRecord,
        pixelConeRadiusMeters, 0.0, visibilityChannelCdlodTerrain);

    resolvedSurfaceBuffer[pixelLinearIndex] = resolvedSample;
}
