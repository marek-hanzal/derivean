// Cohesive Analytical Visibility Buffer Channel 1 compute resolve for Adaptive GPU Terrain patches (305 lines; single
// compute pass unifying 8-byte quantized vertex dequantization, CLAY fast path, two-scale clipmap+Meso normals,
// corner stratigraphy blend, sheer-cliff Horizon 0 stripping, #747 thermal cycle, and VolumeStack mantle projection).
#include "gpu-meshlets/GpuTerrainMeshletShared.slang"
#include "planet-surface/PlanetChartProjectionCommon.slang"
#include "planet-surface/SurfaceThermalCycleOptics.slang"
#include "sparse-sdf/SparseSdfClipmapSampling.slang"
#include "sparse-sdf/VolumeStackCornerHorizonBlend.slang"
#include "sparse-sdf/VolumeStackDistantBedrockRelief.slang"
#include "visibility-buffer/ApplyLiveMesoSurfaceMasks.slang"
#include "visibility-buffer/VisibilityBarycentricCommon.slang"

#ifdef DERIVEAN_DXIL
Sampler2DArray mesoElevationDeltaArray : register(t0, space0) : register(s0, space0);
Sampler2DArray mesoPrimaryMasksArray : register(t1, space0) : register(s1, space0);
Sampler2DArray mesoSecondaryMasksArray : register(t2, space0) : register(s2, space0);
Sampler2DArray mesoTertiaryMasksArray : register(t3, space0) : register(s3, space0);
Texture2D<uint2> visibilityPayloadTexture : register(t4, space0);
ByteAddressBuffer visibilityDepthBuffer : register(t5, space0);
ByteAddressBuffer meshletVertices : register(t6, space0);
ByteAddressBuffer meshletLocalIndices : register(t7, space0);
ByteAddressBuffer columnContextClipmap : register(t8, space0);
ByteAddressBuffer stackRecipes : register(t9, space0);
ByteAddressBuffer stratigraphyRecords : register(t10, space0);
ByteAddressBuffer meshletQuantizationBounds : register(t11, space0);
RWStructuredBuffer<ResolvedSurfaceSample> resolvedSurfaceBuffer : register(u0, space1);
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame : register(b0, space2);
ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms : register(b1, space2);
ConstantBuffer<SparseSdfGridUniforms> gridUniforms : register(b2, space2);
ConstantBuffer<MesoTilePoolUniforms> mesoTilePoolUniforms : register(b3, space2);
#else
[[vk::binding(0, 2)]] ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame;
[[vk::binding(1, 2)]] ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms;
[[vk::binding(2, 2)]] ConstantBuffer<SparseSdfGridUniforms> gridUniforms;
[[vk::binding(3, 2)]] ConstantBuffer<MesoTilePoolUniforms> mesoTilePoolUniforms;
[[vk::binding(0, 0)]] Sampler2DArray mesoElevationDeltaArray;
[[vk::binding(1, 0)]] Sampler2DArray mesoPrimaryMasksArray;
[[vk::binding(2, 0)]] Sampler2DArray mesoSecondaryMasksArray;
[[vk::binding(3, 0)]] Sampler2DArray mesoTertiaryMasksArray;
[[vk::binding(5, 0)]] StructuredBuffer<uint> visibilityDepthBuffer;
[[vk::binding(6, 0)]] StructuredBuffer<GpuTerrainMeshletVertex> meshletVertices;
[[vk::binding(7, 0)]] StructuredBuffer<uint> meshletLocalIndices;
[[vk::binding(8, 0)]] StructuredBuffer<GpuColumnContextCell> columnContextClipmap;
[[vk::binding(9, 0)]] StructuredBuffer<GpuGeologicalStackRecipe> stackRecipes;
[[vk::binding(10, 0)]] StructuredBuffer<GpuColumnStratigraphyRecord> stratigraphyRecords;
[[vk::binding(11, 0)]] StructuredBuffer<GpuTerrainMeshletQuantizationBounds> meshletQuantizationBounds;
[[vk::binding(0, 1)]] RWStructuredBuffer<ResolvedSurfaceSample> resolvedSurfaceBuffer;
[[vk::binding(4, 0)]] Texture2D<uint2> visibilityPayloadTexture;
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
    return meshletVertices.Load<GpuTerrainMeshletVertex>(linearVertexIndex * gpuTerrainMeshletVertexByteStride);
#else
    return meshletVertices[linearVertexIndex];
#endif
}

GpuTerrainMeshletQuantizationBounds loadMeshletResolveQuantizationBounds(uint meshletIndex) {
#ifdef DERIVEAN_DXIL
    return meshletQuantizationBounds.Load<GpuTerrainMeshletQuantizationBounds>(
        meshletIndex * gpuTerrainMeshletQuantizationBoundsByteStride);
#else
    return meshletQuantizationBounds[meshletIndex];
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

    const GpuTerrainMeshletQuantizationBounds meshletBounds = loadMeshletResolveQuantizationBounds(meshletIndex);
    const uint baseVertex = meshletIndex * gpuTerrainMeshletSurfaceVertexCount;
    bool isSkirtVertex0 = false;
    bool isSkirtVertex1 = false;
    bool isSkirtVertex2 = false;
    const uint storageSlot0 = resolveTerrainMeshletStorageVertexSlot(localIndex0, isSkirtVertex0);
    const uint storageSlot1 = resolveTerrainMeshletStorageVertexSlot(localIndex1, isSkirtVertex1);
    const uint storageSlot2 = resolveTerrainMeshletStorageVertexSlot(localIndex2, isSkirtVertex2);
    const GpuTerrainMeshletVertex vertex0 = loadMeshletResolveVertex(baseVertex + storageSlot0);
    const GpuTerrainMeshletVertex vertex1 = loadMeshletResolveVertex(baseVertex + storageSlot1);
    const GpuTerrainMeshletVertex vertex2 = loadMeshletResolveVertex(baseVertex + storageSlot2);
    const float3 chartPosition0 = unpackGpuTerrainMeshletChartPosition(vertex0, meshletBounds, isSkirtVertex0);
    const float3 chartPosition1 = unpackGpuTerrainMeshletChartPosition(vertex1, meshletBounds, isSkirtVertex1);
    const float3 chartPosition2 = unpackGpuTerrainMeshletChartPosition(vertex2, meshletBounds, isSkirtVertex2);

    float3 outward0;
    float3 outward1;
    float3 outward2;
    const float3 eyeRelative0 = projectPlanetChartPointToEyeRelativeMeters(
        surfaceUniforms, chartPosition0.xz, chartPosition0.y, outward0);
    const float3 eyeRelative1 = projectPlanetChartPointToEyeRelativeMeters(
        surfaceUniforms, chartPosition1.xz, chartPosition1.y, outward1);
    const float3 eyeRelative2 = projectPlanetChartPointToEyeRelativeMeters(
        surfaceUniforms, chartPosition2.xz, chartPosition2.y, outward2);

    const VisibilityPixelRayFrame rayFrame = computeVisibilityPixelRayFrame(dispatch.pixelCoordinate, cameraFrame);
    const AnalyticalTriangleDifferentials differentials =
        evaluateAnalyticalTriangleBarycentrics(eyeRelative0, eyeRelative1, eyeRelative2, rayFrame, linearViewDepthMeters);
    const float3 weights = differentials.barycentricWeights;

    const float3 hitChartPointMeters =
        chartPosition0 * weights.x +
        chartPosition1 * weights.y +
        chartPosition2 * weights.z;
    const float3 hitChartNormalRaw =
        unpackGpuTerrainMeshletChartNormal(vertex0) * weights.x +
        unpackGpuTerrainMeshletChartNormal(vertex1) * weights.y +
        unpackGpuTerrainMeshletChartNormal(vertex2) * weights.z;
    const float chartNormalLength = length(hitChartNormalRaw);
    float3 hitChartNormalUnit =
        chartNormalLength > 1.0e-5 ? (hitChartNormalRaw / chartNormalLength) : float3(0.0, 1.0, 0.0);
    const float3 hitOutwardUnit = normalize(outward0 * weights.x + outward1 * weights.y + outward2 * weights.z);

    const float eyeDistanceMeters = max(length(differentials.hitPositionEyeRelativeMeters), 1.0e-3);
    const bool clayGeometryModeEnabled = surfaceUniforms.regionalGeometry.w != 0u;
    const bool mesoPoolActive = mesoTilePoolUniforms.blendWidthsSpacingAndActive.w > 0.5;
    if (clayGeometryModeEnabled) {
        const float raySpreadPerMeter =
            max(length(rayFrame.rayDerivativeX), length(rayFrame.rayDerivativeY)) / max(length(rayFrame.centerRay), 1.0e-5);
        const float pixelConeRadiusMeters = max(eyeDistanceMeters * raySpreadPerMeter, 1.0e-3);
        float analyticalScaledCurvature = 0.0;
        float mesoBlendWeight = 0.0;
        float unusedSlope = 0.0;
        bool mesoHandled = false;
        if (mesoPoolActive) {
            mesoHandled = tryEvaluateTwoScaleLiveMesoNormalAndCurvature(
                gridUniforms, columnContextClipmap, mesoElevationDeltaArray, mesoTilePoolUniforms,
                hitChartPointMeters.xz, pixelConeRadiusMeters, hitChartNormalUnit, analyticalScaledCurvature,
                mesoBlendWeight, unusedSlope);
        }
        if ((!mesoHandled || mesoBlendWeight < 0.999) && (gridUniforms.clipmapDimensionsAndCounts.w & 2u) != 0u) {
            const float macroNormalStepMeters = computeSharedMacroTerrainNormalStepMeters(
                gridUniforms, hitChartPointMeters.xz, pixelConeRadiusMeters);
            float3 sharedMacroNormalUnit = hitChartNormalUnit;
            float sharedMacroCurvature = 0.0;
            sampleSharedMacroTerrainNormalAndCurvatureChart(
                gridUniforms, columnContextClipmap, hitChartPointMeters.xz, hitChartPointMeters.y,
                macroNormalStepMeters, sharedMacroNormalUnit, sharedMacroCurvature);
            hitChartNormalUnit = mesoHandled
                ? normalize(lerp(sharedMacroNormalUnit, hitChartNormalUnit, mesoBlendWeight))
                : sharedMacroNormalUnit;
        }
        const float3 eastTangentUnit = normalize(float3(1.0, 0.0, 0.0) - hitOutwardUnit * hitOutwardUnit.x);
        const float3 southTangentUnit = normalize(cross(eastTangentUnit, hitOutwardUnit));
        const float3 worldCurvedNormalUnit = normalize(
            hitChartNormalUnit.x * eastTangentUnit + hitChartNormalUnit.y * hitOutwardUnit +
            hitChartNormalUnit.z * southTangentUnit);
        ResolvedSurfaceSample claySample;
        claySample.word0 = uint4(
            packOctahedralUnitNormalSnorm16(worldCurvedNormalUnit),
            packGamma2AlbedoAndOcclusionUnorm8x4(float3(0.42, 0.42, 0.42), 1.0),
            0u,
            packResolvedSampleTemperatureAndChannel(288.15, 0.0, false, visibilityChannelGpuTerrainMeshlet));
        claySample.word1 = uint4(0u, 0u, 0u, 0u);
        resolvedSurfaceBuffer[pixelLinearIndex] = claySample;
        return;
    }

    float pixelConeRadiusMeters = 1.0e-3;
    ColumnContextMetadataCorners metadataCorners;
    GpuGeologicalStackRecipe recipe;
    uint stratigraphyIndex = 0u;
    GpuColumnContextCell columnContext = resolveVisibilityColumnContextAndConeRadius(
        gridUniforms, columnContextClipmap, stackRecipes, rayFrame, eyeDistanceMeters, hitChartPointMeters.xz,
        pixelConeRadiusMeters, metadataCorners, recipe, stratigraphyIndex);

    float analyticalScaledCurvature = 0.0;
    const uint columnFlags = (columnContext.packedMetadata >> 24u) & 0xFFu;
    const bool allowLiveMesoNormal =
        mesoPoolActive && ((columnFlags & sparseSdfColumnFlagLiveDepositedOverride) == 0u);
    LiveMesoPhysicalMasksSample mesoPhysicalMasks;
    mesoPhysicalMasks.blendWeight = 0.0;
    mesoPhysicalMasks.primaryMasks = float4(0.0, 0.0, 0.0, 0.0);
    mesoPhysicalMasks.secondaryMasks = float4(0.0, 0.0, 0.0, 0.5);
    mesoPhysicalMasks.tertiaryMasks = float4(0.0, 0.0, 0.0, 0.0);

    bool mesoNormalEvaluated = false;
    float mesoNormalBlendWeight = 0.0;
    if (allowLiveMesoNormal) {
        const LiveMesoPoolQuadrantWeights mesoPreviewWeights =
            evaluateLiveMesoPoolQuadrantWeights(mesoTilePoolUniforms, hitChartPointMeters.xz);
        mesoNormalBlendWeight = saturate(mesoPreviewWeights.blendWeight);
    }
    if ((!allowLiveMesoNormal || mesoNormalBlendWeight < 0.999) &&
        (gridUniforms.clipmapDimensionsAndCounts.w & 2u) != 0u) {
        const float macroNormalStepMeters = computeSharedMacroTerrainNormalStepMeters(
            gridUniforms, hitChartPointMeters.xz, pixelConeRadiusMeters);
        float3 sharedMacroNormalUnit = hitChartNormalUnit;
        float sharedMacroCurvature = 0.0;
        sampleSharedMacroTerrainNormalAndCurvatureChart(
            gridUniforms, columnContextClipmap, hitChartPointMeters.xz, columnContext.elevationAndWater.x,
            macroNormalStepMeters, sharedMacroNormalUnit, sharedMacroCurvature);
        hitChartNormalUnit = sharedMacroNormalUnit;
        analyticalScaledCurvature = sharedMacroCurvature;
    }

    if (allowLiveMesoNormal && mesoNormalBlendWeight > 1.0e-5) {
        applyLiveMesoElevationAndColumnContext(
            gridUniforms, columnContextClipmap, mesoElevationDeltaArray, mesoPrimaryMasksArray, mesoSecondaryMasksArray,
            mesoTertiaryMasksArray, mesoTilePoolUniforms, hitChartPointMeters.xz, pixelConeRadiusMeters, columnContext,
            hitChartNormalUnit, analyticalScaledCurvature, mesoPhysicalMasks);
        mesoNormalEvaluated = true;
    }
    (void)mesoNormalEvaluated;

    const StratigraphicWarpSample centerWarpSample =
        evaluateStratigraphicWarp3D(gridUniforms, hitChartPointMeters, columnContext, recipe, pixelConeRadiusMeters);
    // On sheer vertical cliffs protruding above a lowland-blended referenceTopMeters, erode past the thin dark
    // surficial Horizon 0 soil/cap layer so sheer cliff triangles expose underlying competent bedrock strata cleanly.
    const float cliffNormalUp = max(abs(hitChartNormalUnit.y), 0.05);
    const float cliffSlopeTangent = sqrt(max(1.0 - cliffNormalUp * cliffNormalUp, 0.0)) / cliffNormalUp;
    const float sheerCliffStrataExposure = smoothstep(0.55, 1.35, cliffSlopeTangent);
    const float rawStrataDepthMeters = centerWarpSample.stratigraphicDepthBelowReferenceMeters;
    const float resolvedStrataDepthMeters =
        rawStrataDepthMeters +
        ((rawStrataDepthMeters < 24.0) ? ((24.0 - rawStrataDepthMeters) * sheerCliffStrataExposure) : 0.0);
    StratigraphicHorizonSample horizonSample = evaluateStratigraphicHorizons3D(
        stratigraphyRecords, stratigraphyIndex, columnContext, recipe, resolvedStrataDepthMeters,
        pixelConeRadiusMeters, true);
    horizonSample = blendStratigraphicHorizonSampleAcrossMetadataCorners(
        stratigraphyRecords, columnContext, recipe, resolvedStrataDepthMeters, pixelConeRadiusMeters, metadataCorners,
        horizonSample);

    DifferentialErosionResult erosionResult;
    erosionResult.signedDistanceMeters = 0.0;
    erosionResult.undercutRecessWeight = 0.0;
    erosionResult.ledgeProtrusionWeight = 0.0;
    erosionResult.archWallWeight = 0.0;

    FractureBreakupResult fractureResult;
    fractureResult.signedDistanceMeters = 0.0;
    fractureResult.fractureProximity = 0.0;
    fractureResult.exposedBlockRockMask = 0.0;
    fractureResult.blockAlbedoModulation = 1.0;
    fractureResult.blockMineralTintBias = 0.0;

    // Evaluate surficial mantle slope retention against the real macro/Meso topographic normal BEFORE analytical
    // distant rock-cleavage normal perturbation so procedural cleavage facets never punch boxy holes into turf cover.
    const float3 macroTopographicNormalUnit = hitChartNormalUnit;
    if (surfaceUniforms.regionalGeometry.w == 0u) {
        applyDistantBedrockRelief3D(
            gridUniforms, hitChartPointMeters, pixelConeRadiusMeters, columnContext, recipe, centerWarpSample,
            horizonSample, 1.0, hitChartNormalUnit, analyticalScaledCurvature, fractureResult,
            erosionResult.undercutRecessWeight);
    }

    const float continuousWaterFlagWeight =
        evaluateBilinearColumnFlagWeight(metadataCorners, sparseSdfColumnFlagHasWater);
    const GpuColumnContextCell seasonalColumnContext =
        applyDayTimeSeasonalTemperatureToColumnContext(columnContext, surfaceUniforms);
    SurficialMantleResult mantleResult = evaluateSurficialMantle3D(
        gridUniforms, hitChartPointMeters, fractureResult.signedDistanceMeters, 0.0, seasonalColumnContext, recipe,
        horizonSample, erosionResult, fractureResult, 0.0, true, float4(-1.0, 0.0, 0.0, 0.0),
        macroTopographicNormalUnit, continuousWaterFlagWeight);
    const float liveSurfaceTemperatureKelvin = applyDayTimeThermalCycleToSurficialMantle(
        gridUniforms, surfaceUniforms, hitChartPointMeters, macroTopographicNormalUnit, columnContext, mantleResult);
    applyLiveMesoPhysicalMasksToMantle(mesoPhysicalMasks, columnContext.surficialThicknesses.z, pixelConeRadiusMeters,
                                       mantleResult);
    applyBandBVolumetricGeochemicalVeinsOptics(
        gridUniforms, hitChartPointMeters, centerWarpSample.stratigraphicDepthBelowReferenceMeters, columnContext,
        horizonSample, hitChartNormalUnit, pixelConeRadiusMeters, fractureResult.fractureProximity, mantleResult);

    resolvedSurfaceBuffer[pixelLinearIndex] = packResolvedVolumeStackSurfaceSample(
        gridUniforms, hitChartPointMeters, hitChartNormalUnit, hitOutwardUnit, pixelConeRadiusMeters,
        analyticalScaledCurvature, columnContext, centerWarpSample, horizonSample, erosionResult, fractureResult,
        mantleResult, visibilityChannelGpuTerrainMeshlet, continuousWaterFlagWeight, liveSurfaceTemperatureKelvin);
}
