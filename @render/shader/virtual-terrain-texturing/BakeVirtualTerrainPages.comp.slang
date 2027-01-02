// Cohesive Pass 4 Sparse Virtual Terrain Texturing indirect compute baker (253 lines): evaluates the authoritative
// data-driven terrain stack (ColumnContextClipmap, Live Meso masks, VolumeStack strata/veins, thermal cycle,
// ProceduralPbrTextureCache) once per dirty 128x128 border-padded physical page.
#include "contact-shadows/ContactShadowsCommon.slang"
#include "gpu-meshlets/GpuTerrainMeshletSampling.slang"
#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "planet-surface/SurfaceThermalCycleOptics.slang"
#include "procedural-pbr-cache/ProceduralPbrCacheTypes.slang"
#include "sparse-sdf/VolumeStackCornerHorizonBlend.slang"
#include "sparse-sdf/VolumeStackDistantBedrockRelief.slang"
#include "virtual-terrain-texturing/EvaluateVirtualTerrainMaterialCore.slang"
#include "virtual-terrain-texturing/VirtualTerrainTexturingShared.slang"
#include "visibility-buffer/ApplyLiveMesoSurfaceMasks.slang"

#ifdef DERIVEAN_DXIL
Sampler2DArray<half4> proceduralPbrAlbedoHeightArray : register(t0, space0) : register(s0, space0);
Sampler2DArray<half4> proceduralPbrNormalRoughnessOcclusionArray : register(t1, space0) : register(s1, space0);
Sampler2DArray mesoElevationDeltaArray : register(t2, space0) : register(s2, space0);
Sampler2DArray mesoPrimaryMasksArray : register(t3, space0) : register(s3, space0);
Sampler2DArray mesoSecondaryMasksArray : register(t4, space0) : register(s4, space0);
Sampler2DArray mesoTertiaryMasksArray : register(t5, space0) : register(s5, space0);
ByteAddressBuffer dirtyPageWorkList : register(t6, space0);
ByteAddressBuffer columnContextClipmap : register(t7, space0);
ByteAddressBuffer stackRecipes : register(t8, space0);
ByteAddressBuffer stratigraphyRecords : register(t9, space0);
RWTexture2D<float4> virtualTerrainAlbedoRoughnessAtlas : register(u0, space1);
RWTexture2D<float4> virtualTerrainNormalDetailAtlas : register(u1, space1);
ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms : register(b0, space2);
ConstantBuffer<SparseSdfGridUniforms> gridUniforms : register(b1, space2);
ConstantBuffer<MesoTilePoolUniforms> mesoTilePoolUniforms : register(b2, space2);
ConstantBuffer<ProceduralPbrCacheUniforms> proceduralPbrCacheUniforms : register(b3, space2);
#else
[[vk::binding(0, 2)]] ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms;
[[vk::binding(1, 2)]] ConstantBuffer<SparseSdfGridUniforms> gridUniforms;
[[vk::binding(2, 2)]] ConstantBuffer<MesoTilePoolUniforms> mesoTilePoolUniforms;
[[vk::binding(3, 2)]] ConstantBuffer<ProceduralPbrCacheUniforms> proceduralPbrCacheUniforms;
[[vk::binding(0, 0)]] Sampler2DArray<half4> proceduralPbrAlbedoHeightArray;
[[vk::binding(1, 0)]] Sampler2DArray<half4> proceduralPbrNormalRoughnessOcclusionArray;
[[vk::binding(2, 0)]] Sampler2DArray mesoElevationDeltaArray;
[[vk::binding(3, 0)]] Sampler2DArray mesoPrimaryMasksArray;
[[vk::binding(4, 0)]] Sampler2DArray mesoSecondaryMasksArray;
[[vk::binding(5, 0)]] Sampler2DArray mesoTertiaryMasksArray;
[[vk::binding(6, 0)]] StructuredBuffer<VirtualTerrainDirtyPageJob> dirtyPageWorkList;
[[vk::binding(7, 0)]] StructuredBuffer<GpuColumnContextCell> columnContextClipmap;
[[vk::binding(8, 0)]] StructuredBuffer<GpuGeologicalStackRecipe> stackRecipes;
[[vk::binding(9, 0)]] StructuredBuffer<GpuColumnStratigraphyRecord> stratigraphyRecords;
[[vk::binding(0, 1)]] RWTexture2D<float4> virtualTerrainAlbedoRoughnessAtlas;
[[vk::binding(1, 1)]] RWTexture2D<float4> virtualTerrainNormalDetailAtlas;
#endif

VirtualTerrainDirtyPageJob loadDirtyTerrainPageJob(uint jobIndex) {
#ifdef DERIVEAN_DXIL
    return dirtyPageWorkList.Load<VirtualTerrainDirtyPageJob>(jobIndex * 32u);
#else
    return dirtyPageWorkList[jobIndex];
#endif
}

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 groupIdentifier : SV_GroupID, uint3 groupThreadIdentifier : SV_GroupThreadID) {
    const uint localTexelX = groupIdentifier.x * 8u + groupThreadIdentifier.x;
    const uint localTexelY = groupIdentifier.y * 8u + groupThreadIdentifier.y;
    if (localTexelX >= virtualTerrainPageResolutionTexels || localTexelY >= virtualTerrainPageResolutionTexels) {
        return;
    }

    const VirtualTerrainDirtyPageJob pageJob = loadDirtyTerrainPageJob(groupIdentifier.z);
    const float texelMeters = max(pageJob.pageChartOriginAndTexelMeters.z, 1.0e-3);
    const int2 signedInnerTexel = int2(int(localTexelX) - int(virtualTerrainPageBorderTexels),
                                       int(localTexelY) - int(virtualTerrainPageBorderTexels));
    const float2 chartEastSouthMeters =
        pageJob.pageChartOriginAndTexelMeters.xy + (float2(signedInnerTexel) + float2(0.5, 0.5)) * texelMeters;

    float unusedSampleSlope = 0.0;
    uint unusedSampleMolten = 0u;
    const float surfaceElevationMeters = sampleTerrainMeshletSolidElevationMeters(
        columnContextClipmap, gridUniforms, mesoElevationDeltaArray, mesoTilePoolUniforms, chartEastSouthMeters,
        texelMeters, unusedSampleSlope, unusedSampleMolten);
    const float3 chartPointMeters = float3(chartEastSouthMeters.x, surfaceElevationMeters, chartEastSouthMeters.y);

    ColumnContextMetadataCorners metadataCorners;
    GpuColumnContextCell columnContext =
        sampleColumnContextCellWithMetadataCorners(gridUniforms, columnContextClipmap, chartEastSouthMeters,
                                                   metadataCorners);
    const uint packedMetadata = columnContext.packedMetadata;
    const uint centerRecipeIndex = packedMetadata & 0x3FFu;
    GpuGeologicalStackRecipe recipe = loadGeologicalStackRecipeFromBuffer(stackRecipes, centerRecipeIndex);
    if (metadataCorners.hasRecipeMismatch) {
        blendRecipeMantleFieldsAcrossCorners(
            stackRecipes, metadataCorners.finePackedMetadata, metadataCorners.fineBilinearWeights,
            metadataCorners.coarsePackedMetadata, metadataCorners.coarseBilinearWeights,
            metadataCorners.coarseRingBlendWeight, centerRecipeIndex, recipe);
    }
    const uint stratigraphyIndex = (packedMetadata >> 10u) & 0x3FFu;

    const bool mesoPoolActive = mesoTilePoolUniforms.blendWidthsSpacingAndActive.w > 0.5;
    const uint columnFlags = (packedMetadata >> 24u) & 0xFFu;
    const bool allowLiveMeso = mesoPoolActive && ((columnFlags & sparseSdfColumnFlagLiveDepositedOverride) == 0u);
    float mesoBlendPreview = 0.0;
    if (allowLiveMeso) {
        mesoBlendPreview =
            saturate(evaluateLiveMesoPoolQuadrantWeights(mesoTilePoolUniforms, chartEastSouthMeters).blendWeight);
    }

    float3 chartNormalUnit = float3(0.0, 1.0, 0.0);
    float scaledCurvature = 0.0;
    if (!allowLiveMeso || mesoBlendPreview < 0.999) {
        const float macroStepMeters =
            computeSharedMacroTerrainNormalStepMeters(gridUniforms, chartEastSouthMeters, texelMeters);
        sampleSharedMacroTerrainNormalAndCurvatureChart(
            gridUniforms, columnContextClipmap, chartEastSouthMeters, columnContext.elevationAndWater.x,
            macroStepMeters, chartNormalUnit, scaledCurvature);
    }
    LiveMesoPhysicalMasksSample mesoMasks = { 0.0, float4(0.0), float4(0.0, 0.0, 0.0, 0.5), float4(0.0) };
    if (allowLiveMeso && mesoBlendPreview > 1.0e-5) {
        applyLiveMesoElevationAndColumnContext(
            gridUniforms, columnContextClipmap, mesoElevationDeltaArray, mesoPrimaryMasksArray,
            mesoSecondaryMasksArray, mesoTertiaryMasksArray, mesoTilePoolUniforms, chartEastSouthMeters, texelMeters,
            columnContext, chartNormalUnit, scaledCurvature, mesoMasks);
    }

    const StratigraphicWarpSample warpSample =
        evaluateStratigraphicWarp3D(gridUniforms, chartPointMeters, columnContext, recipe, texelMeters);
    const float cliffUp = max(abs(chartNormalUnit.y), 0.05);
    const float cliffSlope = sqrt(max(1.0 - cliffUp * cliffUp, 0.0)) / cliffUp;
    const float sheerExposure = smoothstep(0.55, 1.35, cliffSlope);
    const float rawStrataDepth = warpSample.stratigraphicDepthBelowReferenceMeters;
    const float resolvedStrataDepth =
        rawStrataDepth + ((rawStrataDepth < 24.0) ? ((24.0 - rawStrataDepth) * sheerExposure) : 0.0);
    StratigraphicHorizonSample horizonSample = evaluateStratigraphicHorizons3D(
        stratigraphyRecords, stratigraphyIndex, columnContext, recipe, resolvedStrataDepth, texelMeters, true);
    horizonSample = blendStratigraphicHorizonSampleAcrossMetadataCorners(
        stratigraphyRecords, columnContext, recipe, resolvedStrataDepth, texelMeters, metadataCorners, horizonSample);

    DifferentialErosionResult erosionResult = { 0.0, 0.0, 0.0, 0.0 };
    FractureBreakupResult fractureResult = { 0.0, 0.0, 0.0, 1.0, 0.0 };
    const float3 macroTopographicNormalUnit = chartNormalUnit;
    applyDistantBedrockRelief3D(
        gridUniforms, chartPointMeters, texelMeters, columnContext, recipe, warpSample, horizonSample, 1.0,
        chartNormalUnit, scaledCurvature, fractureResult, erosionResult.undercutRecessWeight);

    const float waterFlagWeight = evaluateBilinearColumnFlagWeight(metadataCorners, sparseSdfColumnFlagHasWater);
    const GpuColumnContextCell seasonalContext =
        applyDayTimeSeasonalTemperatureToColumnContext(columnContext, surfaceUniforms);
    SurficialMantleResult mantle = evaluateSurficialMantle3D(
        gridUniforms, chartPointMeters, fractureResult.signedDistanceMeters, 0.0, seasonalContext, recipe,
        horizonSample, erosionResult, fractureResult, 0.0, true, float4(-1.0, 0.0, 0.0, 0.0),
        macroTopographicNormalUnit, waterFlagWeight);
    const float surfaceTemperatureKelvin = applyDayTimeThermalCycleToSurficialMantle(
        gridUniforms, surfaceUniforms, chartPointMeters, macroTopographicNormalUnit, columnContext, 1.0, mantle);
    applyLiveMesoPhysicalMasksToMantle(mesoMasks, columnContext.surficialThicknesses.z, texelMeters, mantle);
    applyBandBVolumetricGeochemicalVeinsOptics(
        gridUniforms, chartPointMeters, warpSample.stratigraphicDepthBelowReferenceMeters, columnContext, horizonSample,
        chartNormalUnit, texelMeters, fractureResult.fractureProximity, mantle);

    const float moltenWeight = (columnFlags & sparseSdfColumnFlagMoltenPlate) != 0u ? 1.0 : 0.0;
    const float4 fluidChannels = unpackFluidChannelsUnorm8x4(columnContext.packedFluidChannels);
    const bool consolidatedSurfaceIce =
        ((columnFlags & sparseSdfColumnFlagConsolidatedSeaIce) != 0u) ||
        (fluidChannels.y > 0.5 && fluidChannels.y >= 0.85 * max(fluidChannels.w, 1.0e-3));
    const float waterCoverage = max(
        saturate(waterFlagWeight),
        smoothstep(0.01, 0.14, max(columnContext.waterDepthMeters, saturate(columnContext.macroCoupling.x) * 0.20)));
    float waterContactProximity = 0.0;
    if (waterCoverage > 1.0e-3 && moltenWeight < 0.5 && !consolidatedSurfaceIce && mantle.snowIceCover < 0.65) {
        const float heightAboveWater = max(chartPointMeters.y - columnContext.elevationAndWater.z, 0.0);
        waterContactProximity = saturate(1.0 - heightAboveWater / 6.0) * waterCoverage;
    }

    const float safeUp = max(abs(chartNormalUnit.y), 0.18);
    const float safeHorizontal = max(length(chartNormalUnit.xz), 0.18);
    const float clampedConeMeters = clamp(texelMeters, 1.0e-3, 64.0);
    float4 primaryWeights = float4(0.0, 0.0, 0.0, 0.0);
    float4 cryosphereWeights = float4(0.0, 0.0, 0.0, 0.0);
    float4 lithologyWeights = float4(0.0, 0.0, 0.0, 0.0);
    accumulateSurfaceMatterClassWeights(mantle.primaryMatterClass, 1.0 - mantle.secondaryMatterBlend, primaryWeights,
                                        cryosphereWeights, lithologyWeights);
    accumulateSurfaceMatterClassWeights(mantle.secondaryMatterClass, mantle.secondaryMatterBlend, primaryWeights,
                                        cryosphereWeights, lithologyWeights);

    ResolvedTerrainMatterInputs inputs;
    inputs.materialCoordinatesMeters = chartPointMeters;
    inputs.linearAlbedoRgb = mantle.linearAlbedoRgb;
    inputs.bakedVolumetricOcclusion =
        clamp(1.0 - 0.08 * fractureResult.fractureProximity - 0.06 * erosionResult.undercutRecessWeight, 0.86, 1.0);
    inputs.primarySurfaceWeights = primaryWeights;
    inputs.cryosphereAndSandWeights = cryosphereWeights;
    inputs.bedrockLithologyWeights = lithologyWeights;
    inputs.roughness = mantle.roughness;
    inputs.wetness = mantle.wetness;
    inputs.stratigraphicBandPhase = horizonSample.stratigraphicBandPhase;
    inputs.surfaceTemperatureKelvin = surfaceTemperatureKelvin;
    inputs.moltenPlateWeight = moltenWeight;
    inputs.waterContactProximity = waterContactProximity;
    inputs.stratigraphicHeightMeters = chartPointMeters.y + warpSample.stratigraphicHeightOffsetMeters;
    inputs.fractureProximity = fractureResult.fractureProximity;
    inputs.horizontalFootprintMeters = clamp(clampedConeMeters / safeUp, 1.0e-3, 64.0);
    inputs.verticalFootprintMeters = clamp(clampedConeMeters / safeHorizontal, 1.0e-3, 64.0);
    inputs.isotropicFootprintMeters = clampedConeMeters;
    inputs.stratigraphicFootprintMeters = inputs.verticalFootprintMeters;
    inputs.stratigraphicGradientDirectionChart = warpSample.stratigraphicGradientChart;
    inputs.stratigraphicDipExposure = warpSample.dipExposure;
    inputs.analyticalScaledCurvature = scaledCurvature;

    const uint primaryClass = min(mantle.primaryMatterClass, proceduralPbrMatterClassCount - 1u);
    const bool proceduralPbrSlotReady = proceduralPbrCacheUniforms.cacheStatusAndCounts.x != 0u &&
                                        proceduralPbrCacheUniforms.matterClassSlotAndScale[primaryClass].x >= 0.0;
    float3 bakedAlbedoRgb = min(mantle.linearAlbedoRgb, float3(0.98, 0.98, 0.98));
    float bakedRoughness = clamp(mantle.roughness, 0.10, 0.97);
    float2 encodedOctahedralTangentNormal = encodeOctahedralNormalUnorm2(float3(0.0, 1.0, 0.0));
    float bakedCavityOcclusion = 1.0;
    float bakedFilmWetness = saturate(mantle.wetness);

    if (proceduralPbrSlotReady) {
        const BakedProceduralTerrainMaterialCore materialCore = evaluateProceduralTerrainMaterialCore(
            proceduralPbrCacheUniforms, proceduralPbrAlbedoHeightArray, proceduralPbrNormalRoughnessOcclusionArray,
            inputs, mantle.primaryMatterClass, mantle.secondaryMatterClass, mantle.secondaryMatterBlend,
            chartNormalUnit, float3(0.0, 1.0, 0.0), chartNormalUnit, 1.0, 1.0, surfaceUniforms.surfaceGrid,
            surfaceUniforms.surfaceWeatheringAndValleyHazeParameters);
        bakedAlbedoRgb = materialCore.linearAlbedoRgb;
        bakedRoughness = materialCore.perceptualRoughness;
        bakedCavityOcclusion = materialCore.resolvedCavityAmbientOcclusion;
        bakedFilmWetness = materialCore.effectiveFilmWetness;

        const float3 flattenedGradient =
            (materialCore.combinedChartHeightGradient -
             chartNormalUnit * dot(materialCore.combinedChartHeightGradient, chartNormalUnit)) *
            materialCore.wetNormalFlattening;
        float3 tangentChartUnit = float3(1.0, 0.0, 0.0);
        float3 bitangentChartUnit = float3(0.0, 0.0, 1.0);
        buildCanonicalChartNormalTangentBasis(chartNormalUnit, tangentChartUnit, bitangentChartUnit);
        float2 tangentSlope = float2(dot(flattenedGradient, tangentChartUnit), dot(flattenedGradient, bitangentChartUnit));
        const float slopeMagnitude = length(tangentSlope);
        if (slopeMagnitude > 0.85) {
            tangentSlope *= (0.85 / slopeMagnitude);
        }
        const float3 tangentPerturbedNormalUnit = normalize(float3(-tangentSlope.x, 1.0, -tangentSlope.y));
        encodedOctahedralTangentNormal = encodeOctahedralNormalUnorm2(tangentPerturbedNormalUnit);
    }

    const uint2 destinationTile =
        (pageJob.physicalTileAndVirtualSlot.w & virtualTerrainJobFlagCompressedScratch) != 0u
            ? uint2(groupIdentifier.z % virtualTerrainScratchAtlasColumns,
                    groupIdentifier.z / virtualTerrainScratchAtlasColumns)
            : pageJob.physicalTileAndVirtualSlot.xy;
    const uint2 atlasTexelCoordinate = destinationTile * virtualTerrainPageResolutionTexels +
                                       uint2(localTexelX, localTexelY);
    virtualTerrainAlbedoRoughnessAtlas[atlasTexelCoordinate] =
        float4(sqrt(saturate(bakedAlbedoRgb)), saturate(bakedRoughness));
    virtualTerrainNormalDetailAtlas[atlasTexelCoordinate] = float4(
        encodedOctahedralTangentNormal, saturate((bakedCavityOcclusion - 0.5) * 2.0), saturate(bakedFilmWetness));
}
