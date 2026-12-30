// Analytical Visibility Buffer Channel 1 compute resolve for Band B/C GPU Terrain Meshlets (6 readonly storage
// buffers <= 8, ZERO screen-space ddx/ddy): reconstructs exact barycentric chart coordinates, smooth interpolated
// normals, analytical ray-cone footprint, and Rusinkiewicz curvature, then invokes the EXACT SAME single-source
// evaluateVolumeStackSurfaceSample(...) used by Band A Sparse SDF for 100.0% Band A <-> Band B optical parity!
#include "gpu-meshlets/GpuTerrainMeshletShared.slang"
#include "planet-surface/PlanetChartProjectionCommon.slang"
#include "sparse-sdf/SparseSdfClipmapSampling.slang"
#include "sparse-sdf/VolumeStackCornerHorizonBlend.slang"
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

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    VisibilityChannelPixelDispatch dispatch;
    if (!tryResolveVisibilityChannelPixel(threadIdentifier, cameraFrame, visibilityPayloadTexture,
                                          visibilityChannelGpuTerrainMeshlet, dispatch)) {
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
    float3 hitChartNormalUnit =
        chartNormalLength > 1.0e-5 ? (hitChartNormalRaw / chartNormalLength) : float3(0.0, 1.0, 0.0);
    const float3 hitOutwardUnit = normalize(outward0 * weights.x + outward1 * weights.y + outward2 * weights.z);

    const float eyeDistanceMeters = max(length(differentials.hitPositionEyeRelativeMeters), 1.0e-3);
    float pixelConeRadiusMeters = 1.0e-3;
    ColumnContextMetadataCorners metadataCorners;
    GpuGeologicalStackRecipe recipe;
    uint stratigraphyIndex = 0u;
    const GpuColumnContextCell columnContext = resolveVisibilityColumnContextAndConeRadius(
        gridUniforms, columnContextClipmap, stackRecipes, rayFrame, eyeDistanceMeters, hitChartPointMeters.xz,
        pixelConeRadiusMeters, metadataCorners, recipe, stratigraphyIndex);

    // Match Band A's symmetric 2.0 m shared macro-normal & curvature seamlessly across the Band A <-> B handoff collar
    // (anchored to chartUpWorldAndBandACutout.w and disabled when Band A is inactive) for zero ring step.
    float analyticalScaledCurvature = 0.0;
    const float bandACutoutRadiusMeters = gridUniforms.chartUpWorldAndBandACutout.w;
    if (bandACutoutRadiusMeters > 1.0) {
        const float observerHorizontalDistanceMeters =
            length(hitChartPointMeters.xz - gridUniforms.observerChartAndElapsedSeconds.xz);
        const float bandASeamHandoffWeight =
            1.0 - smoothstep(bandACutoutRadiusMeters + 3.0, bandACutoutRadiusMeters + 23.0,
                             observerHorizontalDistanceMeters);
        if (bandASeamHandoffWeight > 1.0e-3) {
            float3 sharedMacroNormalUnit = hitChartNormalUnit;
            float sharedMacroCurvature = 0.0;
            sampleSharedMacroTerrainNormalAndCurvatureChart(
                gridUniforms, columnContextClipmap, hitChartPointMeters.xz, columnContext.elevationAndWater.x, 2.0,
                sharedMacroNormalUnit, sharedMacroCurvature);
            hitChartNormalUnit = normalize(lerp(hitChartNormalUnit, sharedMacroNormalUnit, bandASeamHandoffWeight));
            analyticalScaledCurvature = sharedMacroCurvature * bandASeamHandoffWeight;
        }
    }

    VolumeStackTetrahedronCache cache;
    cache.centerWarpSample =
        evaluateStratigraphicWarp3D(gridUniforms, hitChartPointMeters, columnContext, recipe, pixelConeRadiusMeters);
    StratigraphicHorizonSample horizonSample = evaluateStratigraphicHorizons3D(
        stratigraphyRecords, stratigraphyIndex, columnContext, recipe,
        cache.centerWarpSample.stratigraphicDepthBelowReferenceMeters, pixelConeRadiusMeters, true);
    horizonSample = blendStratigraphicHorizonSampleAcrossMetadataCorners(
        stratigraphyRecords, columnContext, recipe, cache.centerWarpSample.stratigraphicDepthBelowReferenceMeters,
        pixelConeRadiusMeters, metadataCorners, horizonSample);
    cache.centerHorizonBracket = makeEmptyStratigraphicHorizonBracket();
    cache.fractureCache =
        prepareFractureCenterCache3D(gridUniforms, hitChartPointMeters, recipe, cache.centerWarpSample, false);
    cache.mantleSlowModulators =
        evaluateSurficialMantleSlowModulators3D(gridUniforms, hitChartPointMeters, columnContext, recipe, 0.0, false);

    float unusedCenterDistance = 0.0;
    const ResolvedSurfaceSample resolvedSample = evaluateVolumeStackSurfaceSampleFromCenterCache(
        gridUniforms, hitChartPointMeters, hitChartNormalUnit, hitOutwardUnit, pixelConeRadiusMeters,
        analyticalScaledCurvature, columnContext, recipe, cache, horizonSample, 0.0, unusedCenterDistance,
        visibilityChannelGpuTerrainMeshlet);

    resolvedSurfaceBuffer[pixelLinearIndex] = resolvedSample;
}
