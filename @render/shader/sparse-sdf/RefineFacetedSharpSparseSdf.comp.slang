// Cohesive Band A Pass 1c-B (318 lines): Dedicated Zero-Spill Indirect Faceted Cliff & Embedded Megablock Sharp
// Refiner (< 28 m). Uses slim field-by-field clipmap loading + analytical bilinear terrainGradientXZ (0 extra loads),
// deduplicated Pass 3 erosion cache, precomputed zero-hash megablock/faceted descriptors with asymmetric gravitational
// contact aprons, and 3-tap camera-facing forward-difference normal + 1-step exact planar Newton depth projection.
#include "sparse-sdf/SparseSdfSharpRefineCommon.slang"
#include "sparse-sdf/VolumeStackErosion.slang"
#include "sparse-sdf/VolumeStackFacetedFastCache.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame : register(b0, space2);
ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms : register(b1, space2);
ConstantBuffer<SparseSdfGridUniforms> gridUniforms : register(b2, space2);
ByteAddressBuffer columnContextClipmap : register(t0, space0);
ByteAddressBuffer stackRecipes : register(t1, space0);
ByteAddressBuffer stratigraphyRecords : register(t2, space0);
ByteAddressBuffer sharpTileRecordsBuffer : register(t3, space0);
WTexture2D<uint2> visibilityPayloadTexture : register(u0, space1);
RWStructuredBuffer<uint> visibilityDepthBuffer : register(u1, space1);
RWStructuredBuffer<ResolvedSurfaceSample> resolvedSurfaceBuffer : register(u2, space1);
#else
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame;
ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms;
ConstantBuffer<SparseSdfGridUniforms> gridUniforms;
StructuredBuffer<GpuColumnContextCell> columnContextClipmap;
StructuredBuffer<GpuGeologicalStackRecipe> stackRecipes;
StructuredBuffer<GpuColumnStratigraphyRecord> stratigraphyRecords;
StructuredBuffer<SparseSdfSharpTileRecord> sharpTileRecordsBuffer;
RWStructuredBuffer<uint> visibilityDepthBuffer;
RWStructuredBuffer<ResolvedSurfaceSample> resolvedSurfaceBuffer;
WTexture2D<uint2> visibilityPayloadTexture;
#endif

// Deduplicated scoped Pass 3 erosion linearization: computes slow erosion noise ONCE and frees warp/bracket regs!
float2 computeCenterErosionLinearizationMeters(float3 hitPointMeters, float baseSignedDistanceMeters,
                                               float inverseSlopeMagnitude, GpuColumnContextCell columnContext,
                                               GpuGeologicalStackRecipe recipe, uint stratigraphyIndex,
                                               float filterWidthMeters) {
    const float carvingGate = saturate(columnContext.gatesAndExposure.y) * saturate(columnContext.gatesAndExposure.z);
    const float slopeGradient = max(columnContext.elevationAndWater.w, 0.0);
    if (carvingGate <= 1.0e-4 || slopeGradient <= 0.24 ||
        (recipe.pass2And3Carving.z <= 1.0e-3 && recipe.pass2And3Carving.w <= 1.0e-3 &&
         recipe.pass3ArchAndPrecipitate.z <= 1.0e-3 && recipe.pass3OverhangAndArch.z <= 0.5)) {
        return float2(0.0, 0.0);
    }

    const StratigraphicWarpSample centerWarp =
        evaluateStratigraphicWarp3D(gridUniforms, hitPointMeters, columnContext, recipe, filterWidthMeters);
    StratigraphicHorizonBracket bracket;
    const StratigraphicHorizonSample centerHorizon = evaluateStratigraphicHorizonsAndBracket3D(
        stratigraphyRecords, stratigraphyIndex, columnContext, recipe,
        centerWarp.stratigraphicDepthBelowReferenceMeters, filterWidthMeters, false, bracket);
    const DifferentialErosionSlowCache slowCache =
        captureDifferentialErosionSlowCache3D(gridUniforms, hitPointMeters, columnContext, recipe, centerWarp, 1.0);
    const float centerSmoothErosionMeters = evaluateDifferentialErosionDistanceFromSlowCache3D(
        hitPointMeters, baseSignedDistanceMeters, columnContext, recipe, centerHorizon, 1.0, slowCache);
    float centerErosionOffsetMeters = centerSmoothErosionMeters - baseSignedDistanceMeters;
    if (recipe.pass3OverhangAndArch.z > 0.5 && recipe.pass3OverhangAndArch.w > 0.5) {
        const DifferentialErosionResult archErosion = evaluateDifferentialErosion3D(
            gridUniforms, hitPointMeters, baseSignedDistanceMeters, columnContext, recipe, centerWarp, centerHorizon,
            1.0);
        centerErosionOffsetMeters = archErosion.signedDistanceMeters - baseSignedDistanceMeters;
    }

    const uint horizonCount = loadStratigraphyHorizonCount(stratigraphyRecords, stratigraphyIndex);
    if (horizonCount <= 1u && recipe.pass2Horizons.w <= 0.05 && recipe.pass3ArchAndPrecipitate.z <= 1.0e-3) {
        return float2(centerErosionOffsetMeters, 0.0);
    }
    const float verticalStepMeters = 0.025;
    const float upperDepthMeters =
        centerWarp.stratigraphicDepthBelowReferenceMeters - centerWarp.stratigraphicGradientChart.y * verticalStepMeters;
    const StratigraphicHorizonSample upperHorizon = evaluateStratigraphicHorizonFromBracket3D(
        stratigraphyRecords, stratigraphyIndex, columnContext, recipe, upperDepthMeters, filterWidthMeters, bracket);
    const float upperBaseMeters = baseSignedDistanceMeters + verticalStepMeters * inverseSlopeMagnitude;
    const float upperSmoothErosionMeters = evaluateDifferentialErosionDistanceFromSlowCache3D(
        hitPointMeters + float3(0.0, verticalStepMeters, 0.0), upperBaseMeters, columnContext, recipe, upperHorizon, 1.0,
        slowCache);
    const float erosionVerticalSlope = clamp(
        ((upperSmoothErosionMeters - upperBaseMeters) - (centerSmoothErosionMeters - baseSignedDistanceMeters)) *
            (1.0 / verticalStepMeters),
        -4.0, 4.0);
    return float2(centerErosionOffsetMeters, erosionVerticalSlope);
}

float evaluateFacetedTapDistanceMeters(float3 offsetMeters, float3 centerHitPointMeters, float solidElevationMeters,
                                       float2 terrainGradientXZ, float inverseSlopeMagnitude, float slopeGradient,
                                       float fluidMask, float centerErosionOffsetMeters, float erosionVerticalSlope,
                                       float facetedGate, FacetedCliffBlockCache cleavageCache,
                                       FacetedCliffTetrahedronCache facetedTetrahedronCache,
                                       CachedMegablockDescriptor primaryBlock, CachedMegablockDescriptor secondaryBlock,
                                       float megablockSinkOffsetMeters, SharpMantleScalarTerms mantleTerms,
                                       float stackWeight, float carvingEnvelope) {
    const float3 tapPoint = centerHitPointMeters + offsetMeters;
    const float deltaGroundMeters = dot(terrainGradientXZ, offsetMeters.xz);
    const float localElevation = solidElevationMeters + deltaGroundMeters;
    const float tapBaseSignedDistanceMeters = (tapPoint.y - localElevation) * inverseSlopeMagnitude;
    float tapSculpted = tapBaseSignedDistanceMeters + centerErosionOffsetMeters + erosionVerticalSlope * offsetMeters.y;
    if (facetedTetrahedronCache.active) {
        tapSculpted = evaluateFacetedCliffDistanceFromTetrahedronCache(
            offsetMeters, tapSculpted, facetedGate, cleavageCache, facetedTetrahedronCache);
    }
    if (primaryBlock.active) {
        const float3 tapDeltaRelativeToGround =
            float3(offsetMeters.x, offsetMeters.y - deltaGroundMeters, offsetMeters.z);
        float blockDistance = evaluateCachedMegablockDescriptorMeters(primaryBlock, tapDeltaRelativeToGround);
        if (secondaryBlock.active) {
            blockDistance =
                min(blockDistance, evaluateCachedMegablockDescriptorMeters(secondaryBlock, tapDeltaRelativeToGround));
        }
        const float tapApronRadiusMeters = computeGravitationalContactApronRadiusMeters(
            tapPoint.y - localElevation, slopeGradient, fluidMask, 0.42, 0.05);
        tapSculpted = polynomialSmoothMin(tapSculpted, blockDistance + megablockSinkOffsetMeters, tapApronRadiusMeters);
    }
    return applySharpScalarMantleMeters(tapSculpted, tapBaseSignedDistanceMeters, mantleTerms, stackWeight,
                                        carvingEnvelope);
}

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 groupIdentifier : SV_GroupID, uint3 groupThreadIdentifier : SV_GroupThreadID) {
    const uint sharpTileCapacityPerKind = gridUniforms.clipmapDimensionsAndCounts.z;
    if ((gridUniforms.clipmapDimensionsAndCounts.w & 1u) == 0u || groupIdentifier.x >= sharpTileCapacityPerKind) {
        return;
    }
    SharpTilePixelContext pixel;
    if (!tryDecodeSharpTilePixel(sharpTileCapacityPerKind + groupIdentifier.x, groupThreadIdentifier.xy,
                                 sharpTileRecordsBuffer, visibilityDepthBuffer, resolvedSurfaceBuffer, cameraFrame,
                                 surfaceUniforms, pixel)) {
        return;
    }

    float2 terrainGradientXZ = float2(0.0, 0.0);
    const GpuColumnContextCell columnContext = sampleSlimColumnGeometryContextAndGradient(
        gridUniforms, columnContextClipmap, pixel.coarseHitPointMeters.xz, terrainGradientXZ);
    const uint recipeIndex = columnContext.packedMetadata & 0x3FFu;
    const uint stratigraphyIndex = (columnContext.packedMetadata >> 10u) & 0x3FFu;
    const GpuGeologicalStackRecipe recipe = loadGeologicalStackRecipeFromBuffer(stackRecipes, recipeIndex);
    const float carvingEnvelope = computeBandACarvingEnvelope(gridUniforms, pixel.coarseHitPointMeters);
    const float solidElevationMeters = columnContext.elevationAndWater.x;
    const float slopeGradient = max(columnContext.elevationAndWater.w, 0.0);
    const float inverseSlopeMagnitude = rsqrt(1.0 + slopeGradient * slopeGradient);
    const float stackWeight = saturate(columnContext.gatesAndExposure.z);
    const float dryActiveWeight = stackWeight * carvingEnvelope * (1.0 - saturate(columnContext.macroCoupling.x));
    const float baseSignedDistanceMeters = (pixel.coarseHitPointMeters.y - solidElevationMeters) * inverseSlopeMagnitude;
    if (dryActiveWeight <= 1.0e-3 || abs(baseSignedDistanceMeters) > 10.5 ||
        (recipe.pass3ArchAndPrecipitate.z > 0.05 &&
         (slopeGradient > 0.10 || saturate(columnContext.gatesAndExposure.y) > 0.05))) {
        resolvedSurfaceBuffer[pixel.pixelLinearIndex].word0.w = sparseSdfSharpPrecomputeSmoothTurfTag;
        return;
    }

    const uint planetSeed =
        uint(gridUniforms.anchorWorldWholeMetersAndSeedLow.w) ^ asuint(gridUniforms.anchorWorldFractionAndSeedHigh.w);
    const float columnarWeight = saturate(recipe.pass4ColumnarCooling.x);
    const float iceColdGate = 1.0 - smoothstep(270.0, 276.0, columnContext.tectonicAndClimate.z);
    const float activeGlacialIceMask =
        smoothstep(0.05, 0.55, max(recipe.pass5Cryosphere.y, 0.0) * saturate(columnContext.macroCoupling.z)) *
        iceColdGate;
    const float facetedGate = saturate(recipe.pass4FacetedAndMegablocks.x) * (1.0 - 0.85 * columnarWeight) *
                              smoothstep(0.40, 0.82, slopeGradient) * (1.0 - 0.75 * activeGlacialIceMask) *
                              dryActiveWeight;
    const float edgeBevelMeters = clamp(recipe.pass4And5Talus.y, 0.02, 0.14);
    const float megablockWeight = saturate(recipe.pass4FacetedAndMegablocks.z) * (1.0 - 0.75 * columnarWeight);
    const float megablockGate = megablockWeight * (1.0 - smoothstep(0.65, 1.45, slopeGradient)) *
                                (1.0 - 0.85 * activeGlacialIceMask) * dryActiveWeight;
    const float maximumMegablockRadiusMeters = clamp(recipe.pass4FacetedAndMegablocks.w, 2.0, 4.8);
    const float heroCellSpacingMeters = clamp(maximumMegablockRadiusMeters * 1.95, 7.6, 9.6);
    const float megablockOccupancy = lerp(0.58, 0.36, megablockWeight);
    const float megablockSinkOffsetMeters = (1.0 - smoothstep(0.02, 0.34, megablockGate)) * 3.2;
    const float cosineSlope = rsqrt(1.0 + min(slopeGradient, 2.0) * min(slopeGradient, 2.0));
    const float centerHeightAboveGround = pixel.coarseHitPointMeters.y - solidElevationMeters;

    SurfaceCellPair2D heroCells = makeEmptySurfaceCellPair2D();
    SurfaceCellPair2D companionCells = makeEmptySurfaceCellPair2D();
    float heroPrimaryDistance = 1.0e5;
    float companionPrimaryDistance = 1.0e5;
    if (megablockGate > 1.0e-3 && megablockSinkOffsetMeters < maximumMegablockRadiusMeters * 0.85) {
        if (abs(centerHeightAboveGround) < maximumMegablockRadiusMeters + 1.8) {
            heroCells = captureSurfaceHexagonalFieldTierWithDistance2D(
                0u, gridUniforms, pixel.coarseHitPointMeters.xz, heroCellSpacingMeters, centerHeightAboveGround,
                cosineSlope, 1.5, maximumMegablockRadiusMeters, megablockOccupancy, edgeBevelMeters,
                planetSeed ^ 0x4D454700u, heroPrimaryDistance);
        }
        if (megablockSinkOffsetMeters < 1.9 && abs(centerHeightAboveGround) < 3.4) {
            companionCells = captureSurfaceHexagonalFieldTierWithDistance2D(
                1u, gridUniforms, pixel.coarseHitPointMeters.xz + float2(3.1, 1.9), 5.2, centerHeightAboveGround,
                cosineSlope, 0.90, 1.9, megablockOccupancy + 0.18, edgeBevelMeters, planetSeed ^ 0x424F5500u,
                companionPrimaryDistance);
        }
    }
    const bool hasMegablockCells = heroCells.activeCellCount > 0u || companionCells.activeCellCount > 0u;
    if (facetedGate <= 1.0e-3 && !hasMegablockCells) {
        resolvedSurfaceBuffer[pixel.pixelLinearIndex].word0.w = sparseSdfSharpPrecomputeSmoothTurfTag;
        return;
    }

    const float sdfFilterWidthMeters = min(pixel.pixelConeRadiusMeters, 0.012);
    const float2 erosionLinearization =
        facetedGate > 1.0e-3
            ? computeCenterErosionLinearizationMeters(pixel.coarseHitPointMeters, baseSignedDistanceMeters,
                                                      inverseSlopeMagnitude, columnContext, recipe, stratigraphyIndex,
                                                      sdfFilterWidthMeters)
            : float2(0.0, 0.0);
    const float centerErosionOffsetMeters = erosionLinearization.x;
    const float erosionVerticalSlope = erosionLinearization.y;

    float pass4BSignedDistanceMeters = baseSignedDistanceMeters + centerErosionOffsetMeters;
    float creviceProximity = 0.0;
    float exposedBlockRockMask = 0.0;
    float blockAlbedoModulation = 1.0;
    float blockMineralTintBias = 0.0;

    FacetedCliffBlockCache cleavageCache = makeEmptyFacetedCliffBlockCache();
    FacetedCliffTetrahedronCache facetedTetrahedronCache = (FacetedCliffTetrahedronCache)0;
    if (facetedGate > 1.0e-3 && abs(pass4BSignedDistanceMeters) < 6.5) {
        const float blockScaleMeters = clamp(recipe.pass4FacetedAndMegablocks.y, 2.2, 9.0);
        cleavageCache =
            captureFacetedCliffBlockCache3D(gridUniforms, pixel.coarseHitPointMeters, columnContext, blockScaleMeters);
        pass4BSignedDistanceMeters = captureFacetedCliffTetrahedronCache(
            gridUniforms, pixel.coarseHitPointMeters, pass4BSignedDistanceMeters, columnContext, blockScaleMeters,
            edgeBevelMeters, facetedGate, planetSeed, cleavageCache, facetedTetrahedronCache, creviceProximity,
            exposedBlockRockMask, blockAlbedoModulation, blockMineralTintBias);
    }

    // Precompute at most the 2 closest megablock descriptors across hero + companion combined (zero hashes in taps!).
    CachedMegablockDescriptor primaryBlock = (CachedMegablockDescriptor)0;
    CachedMegablockDescriptor secondaryBlock = (CachedMegablockDescriptor)0;
    if (hasMegablockCells && abs(pass4BSignedDistanceMeters) < 8.5) {
        const float winningBlockDistance = min(heroPrimaryDistance, companionPrimaryDistance);
        const float gatedMegablockDistance = winningBlockDistance + megablockSinkOffsetMeters;
        const float centerApronRadiusMeters = computeGravitationalContactApronRadiusMeters(
            centerHeightAboveGround, slopeGradient, saturate(columnContext.macroCoupling.x), 0.42, 0.05);
        const float unioned =
            polynomialSmoothMin(pass4BSignedDistanceMeters, gatedMegablockDistance, centerApronRadiusMeters);
        const float blockDominance = smoothstep(0.01, 0.10, pass4BSignedDistanceMeters - unioned);
        exposedBlockRockMask = max(exposedBlockRockMask, blockDominance);
        blockAlbedoModulation = lerp(blockAlbedoModulation, 1.08, blockDominance);
        blockMineralTintBias = lerp(blockMineralTintBias, -0.14, blockDominance);
        pass4BSignedDistanceMeters = unioned;

        if (blockDominance > 0.01 || abs(gatedMegablockDistance - pass4BSignedDistanceMeters) < 0.35) {
            const bool heroWins = heroPrimaryDistance <= companionPrimaryDistance;
            const float2 heroPlaneUnits =
                heroCells.activeCellCount > 0u
                    ? computeWorldLockedCoolingPlaneUnits(gridUniforms, pixel.coarseHitPointMeters.xz,
                                                          heroCellSpacingMeters)
                    : float2(0.0, 0.0);
            const float2 companionPlaneUnits =
                companionCells.activeCellCount > 0u
                    ? computeWorldLockedCoolingPlaneUnits(gridUniforms, pixel.coarseHitPointMeters.xz + float2(3.1, 1.9),
                                                          5.2)
                    : float2(0.0, 0.0);
            if (heroWins && heroCells.activeCellCount > 0u) {
                primaryBlock = buildCachedMegablockDescriptor(
                    heroCells.primaryCellCoordinate, heroPlaneUnits, heroCellSpacingMeters, centerHeightAboveGround,
                    cosineSlope, 1.5, maximumMegablockRadiusMeters, edgeBevelMeters, planetSeed ^ 0x4D454700u);
                if (companionCells.activeCellCount > 0u && (companionPrimaryDistance - heroPrimaryDistance) < 0.35) {
                    secondaryBlock = buildCachedMegablockDescriptor(
                        companionCells.primaryCellCoordinate, companionPlaneUnits, 5.2, centerHeightAboveGround,
                        cosineSlope, 0.90, 1.9, edgeBevelMeters, planetSeed ^ 0x424F5500u);
                } else if (heroCells.activeCellCount >= 2u) {
                    secondaryBlock = buildCachedMegablockDescriptor(
                        heroCells.secondaryCellCoordinate, heroPlaneUnits, heroCellSpacingMeters,
                        centerHeightAboveGround, cosineSlope, 1.5, maximumMegablockRadiusMeters, edgeBevelMeters,
                        planetSeed ^ 0x4D454700u);
                }
            } else if (companionCells.activeCellCount > 0u) {
                primaryBlock = buildCachedMegablockDescriptor(
                    companionCells.primaryCellCoordinate, companionPlaneUnits, 5.2, centerHeightAboveGround,
                    cosineSlope, 0.90, 1.9, edgeBevelMeters, planetSeed ^ 0x424F5500u);
                if (heroCells.activeCellCount > 0u && (heroPrimaryDistance - companionPrimaryDistance) < 0.35) {
                    secondaryBlock = buildCachedMegablockDescriptor(
                        heroCells.primaryCellCoordinate, heroPlaneUnits, heroCellSpacingMeters, centerHeightAboveGround,
                        cosineSlope, 1.5, maximumMegablockRadiusMeters, edgeBevelMeters, planetSeed ^ 0x4D454700u);
                } else if (companionCells.activeCellCount >= 2u) {
                    secondaryBlock = buildCachedMegablockDescriptor(
                        companionCells.secondaryCellCoordinate, companionPlaneUnits, 5.2, centerHeightAboveGround,
                        cosineSlope, 0.90, 1.9, edgeBevelMeters, planetSeed ^ 0x424F5500u);
                }
            }
        }
    }

    if (!facetedTetrahedronCache.active && exposedBlockRockMask <= 0.02) {
        resolvedSurfaceBuffer[pixel.pixelLinearIndex].word0.w = sparseSdfSharpPrecomputeSmoothTurfTag;
        return;
    }

    SharpMantleScalarTerms mantleTerms;
    float centerDistanceMeters = 0.0;
    float crossfadeWeight = 0.0;
    float gradientStepMeters = 0.008;
    float3 axisSign = float3(-1.0, -1.0, -1.0);
    float fluidMask = 0.0;
    prepareSharpMantleAndForwardPass(
        gridUniforms, pixel, columnContext, recipe, slopeGradient, columnarWeight, pass4BSignedDistanceMeters,
        baseSignedDistanceMeters, stackWeight, carvingEnvelope, mantleTerms, centerDistanceMeters, crossfadeWeight,
        gradientStepMeters, axisSign, fluidMask);
    const float sampleDistanceX = evaluateFacetedTapDistanceMeters(
        float3(axisSign.x * gradientStepMeters, 0.0, 0.0), pixel.coarseHitPointMeters, solidElevationMeters,
        terrainGradientXZ, inverseSlopeMagnitude, slopeGradient, fluidMask, centerErosionOffsetMeters,
        erosionVerticalSlope, facetedGate, cleavageCache, facetedTetrahedronCache, primaryBlock, secondaryBlock,
        megablockSinkOffsetMeters, mantleTerms, stackWeight, carvingEnvelope);
    const float sampleDistanceY = evaluateFacetedTapDistanceMeters(
        float3(0.0, axisSign.y * gradientStepMeters, 0.0), pixel.coarseHitPointMeters, solidElevationMeters,
        terrainGradientXZ, inverseSlopeMagnitude, slopeGradient, fluidMask, centerErosionOffsetMeters,
        erosionVerticalSlope, facetedGate, cleavageCache, facetedTetrahedronCache, primaryBlock, secondaryBlock,
        megablockSinkOffsetMeters, mantleTerms, stackWeight, carvingEnvelope);
    const float sampleDistanceZ = evaluateFacetedTapDistanceMeters(
        float3(0.0, 0.0, axisSign.z * gradientStepMeters), pixel.coarseHitPointMeters, solidElevationMeters,
        terrainGradientXZ, inverseSlopeMagnitude, slopeGradient, fluidMask, centerErosionOffsetMeters,
        erosionVerticalSlope, facetedGate, cleavageCache, facetedTetrahedronCache, primaryBlock, secondaryBlock,
        megablockSinkOffsetMeters, mantleTerms, stackWeight, carvingEnvelope);
    finalizeSharpForwardDifferenceAndCommit(
        surfaceUniforms, visibilityPayloadTexture, visibilityDepthBuffer, resolvedSurfaceBuffer, pixel,
        centerDistanceMeters, float3(sampleDistanceX, sampleDistanceY, sampleDistanceZ), axisSign, gradientStepMeters,
        crossfadeWeight, creviceProximity, exposedBlockRockMask, blockAlbedoModulation, blockMineralTintBias,
        pass4BSignedDistanceMeters);
}
