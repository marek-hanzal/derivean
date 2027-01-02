// Cohesive Band A Pass 1c-B Dedicated Zero-Spill Indirect Embedded Megablock Sharp Refiner (< 28 m, 263 lines):
// sharpens millimeter-crisp analytical polyhedral normals & bounded planar Newton polish on gentle-terrain embedded
// megablocks (where baseSignedDistance matches BakeSparseSdfBricks identically), while cleanly delegating steep cliff
// walls to watertight 0.125 m Ring-0 baked brick-atlas normals so zero cell-edge moire or depth-step seams can form.
#include "sparse-sdf/SparseSdfCliffDistanceEnvelope.slang"
#include "sparse-sdf/SparseSdfSharpRefineCommon.slang"
#include "sparse-sdf/VolumeStackFacetedFastCache.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame : register(b0, space2);
ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms : register(b1, space2);
ConstantBuffer<SparseSdfGridUniforms> gridUniforms : register(b2, space2);
ByteAddressBuffer columnContextClipmap : register(t0, space0);
ByteAddressBuffer stackRecipes : register(t1, space0);
ByteAddressBuffer sharpTileRecordsBuffer : register(t2, space0);
WTexture2D<uint2> visibilityPayloadTexture : register(u0, space1);
RWStructuredBuffer<uint> visibilityDepthBuffer : register(u1, space1);
RWStructuredBuffer<ResolvedSurfaceSample> resolvedSurfaceBuffer : register(u2, space1);
#else
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame;
ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms;
ConstantBuffer<SparseSdfGridUniforms> gridUniforms;
StructuredBuffer<GpuColumnContextCell> columnContextClipmap;
StructuredBuffer<GpuGeologicalStackRecipe> stackRecipes;
StructuredBuffer<SparseSdfSharpTileRecord> sharpTileRecordsBuffer;
RWStructuredBuffer<uint> visibilityDepthBuffer;
RWStructuredBuffer<ResolvedSurfaceSample> resolvedSurfaceBuffer;
WTexture2D<uint2> visibilityPayloadTexture;
#endif

float evaluateFacetedTapDistanceMeters(float3 offsetMeters, float centerBaseSignedDistanceMeters,
                                       float2 terrainGradientXZ, float inverseSlopeMagnitude, float slopeGradient,
                                       float fluidMask, CachedMegablockDescriptor primaryBlock,
                                       CachedMegablockDescriptor secondaryBlock, float megablockSinkMeters,
                                       float maximumBoulderProtrusionMeters, float megablockGate,
                                       SharpMantleScalarTerms mantleTerms, float stackWeight,
                                       float carvingEnvelope) {
    const float deltaGroundMeters = dot(terrainGradientXZ, offsetMeters.xz);
    const float tapBaseSignedDistanceMeters =
        centerBaseSignedDistanceMeters + (offsetMeters.y - deltaGroundMeters) * inverseSlopeMagnitude;
    float tapSculpted = tapBaseSignedDistanceMeters;
    if (primaryBlock.active) {
        const float3 tapDeltaRelativeToGround =
            float3(offsetMeters.x, (offsetMeters.y - deltaGroundMeters) * inverseSlopeMagnitude, offsetMeters.z);
        float blockDistance = evaluateCachedMegablockDescriptorMeters(primaryBlock, tapDeltaRelativeToGround);
        if (secondaryBlock.active) {
            blockDistance =
                min(blockDistance, evaluateCachedMegablockDescriptorMeters(secondaryBlock, tapDeltaRelativeToGround));
        }
        const float groundedBlockDistance =
            max(blockDistance + megablockSinkMeters, tapSculpted - maximumBoulderProtrusionMeters);
        const float tapApronRadiusMeters =
            computeGravitationalContactApronRadiusMeters(
                tapBaseSignedDistanceMeters, slopeGradient, fluidMask, 0.42, 0.05) *
            smoothstep(0.0, 0.25, megablockGate);
        tapSculpted = polynomialSmoothMin(tapSculpted, groundedBlockDistance, max(tapApronRadiusMeters, 1.0e-4));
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
    const GpuGeologicalStackRecipe recipe = loadGeologicalStackRecipeFromBuffer(stackRecipes, recipeIndex);
    const float carvingEnvelope = computeBandACarvingEnvelope(gridUniforms, pixel.coarseHitPointMeters);
    const float solidElevationMeters = columnContext.elevationAndWater.x;
    const float slopeGradient = max(columnContext.elevationAndWater.w, 0.0);
    const float inverseSlopeMagnitude = rsqrt(1.0 + slopeGradient * slopeGradient);
    const float stackWeight = saturate(columnContext.gatesAndExposure.z);
    const float dryActiveWeight = stackWeight * carvingEnvelope * (1.0 - saturate(columnContext.macroCoupling.x));
    const float columnarWeight = saturate(recipe.pass4ColumnarCooling.x);
    const float megablockWeight = saturate(recipe.pass4FacetedAndMegablocks.z) * (1.0 - 0.75 * columnarWeight);
    const bool hasCliffFacetOrFractureOptics =
        (recipe.pass4FacetedAndMegablocks.x > 1.0e-3 && slopeGradient > 0.24) ||
        recipe.pass4FracturePrimary.w > 1.0e-4;
    const uint fallbackPrecomputeTag =
        hasCliffFacetOrFractureOptics ? 0u : sparseSdfSharpPrecomputeSmoothTurfTag;
    // Delegate steep cliff walls cleanly via smoothedSlopeGateProfile.y (zero unsmoothed slope step!) while preserving
    // Pass 4a/4b fast resolve optics on active precipitate corridors (gatesAndExposure.y > 0.05) and faceted cliffs.
    if (dryActiveWeight <= 1.0e-3 || megablockWeight <= 1.0e-3 ||
        (recipe.pass3ArchAndPrecipitate.z > 0.05 && saturate(columnContext.gatesAndExposure.y) > 0.05)) {
        commitSharpFallbackPrecomputeTag(visibilityPayloadTexture, resolvedSurfaceBuffer, pixel, fallbackPrecomputeTag);
        return;
    }

    float baseSignedDistanceMeters = 0.0;
    float4 smoothedSlopeGateProfile = float4(0.0, 0.0, 0.0, 1.0);
    sampleLightweightCliffDistanceAndSlopeProfile(
        gridUniforms, columnContextClipmap, pixel.coarseHitPointMeters, solidElevationMeters, slopeGradient,
        baseSignedDistanceMeters, smoothedSlopeGateProfile);
    if (abs(baseSignedDistanceMeters) > 8.5 || smoothedSlopeGateProfile.y <= 0.02) {
        commitSharpFallbackPrecomputeTag(visibilityPayloadTexture, resolvedSurfaceBuffer, pixel, fallbackPrecomputeTag);
        return;
    }

    const uint planetSeed =
        uint(gridUniforms.anchorWorldWholeMetersAndSeedLow.w) ^ asuint(gridUniforms.anchorWorldFractionAndSeedHigh.w);
    const float iceColdGate = 1.0 - smoothstep(270.0, 276.0, columnContext.tectonicAndClimate.z);
    const float activeGlacialIceMask =
        smoothstep(0.05, 0.55, max(recipe.pass5Cryosphere.y, 0.0) * saturate(columnContext.macroCoupling.z)) *
        iceColdGate;
    const float edgeBevelMeters = clamp(recipe.pass4And5Talus.y, 0.02, 0.14);
    const float megablockEnvironmentGate = megablockWeight * (1.0 - 0.85 * activeGlacialIceMask) * dryActiveWeight;
    const float megablockGate = megablockEnvironmentGate * smoothedSlopeGateProfile.y;
    const float maximumMegablockRadiusMeters = clamp(recipe.pass4FacetedAndMegablocks.w, 2.0, 4.8);
    const float heroCellSpacingMeters = 9.2;
    const float megablockOccupancy = lerp(0.58, 0.36, megablockWeight);
    const float boulderOuterFade = 1.0 - smoothstep(4.8, 8.2, abs(baseSignedDistanceMeters));
    const float environmentFade = smoothstep(0.0, 0.50, megablockEnvironmentGate);
    const float boulderGate = smoothedSlopeGateProfile.y * environmentFade;
    const float maximumBoulderProtrusionMeters = 3.40 * boulderOuterFade;
    const float megablockSinkMeters = (1.0 - boulderGate) * 2.20;
    const float centerHeightAboveGround = baseSignedDistanceMeters;

    SurfaceCellPair2D heroCells = makeEmptySurfaceCellPair2D();
    SurfaceCellPair2D companionCells = makeEmptySurfaceCellPair2D();
    float heroPrimaryDistance = 1.0e5;
    float companionPrimaryDistance = 1.0e5;
    if (megablockGate > 1.0e-3) {
        if (abs(centerHeightAboveGround) < maximumMegablockRadiusMeters + 1.8) {
            heroCells = captureSurfaceHexagonalFieldTierWithDistance2D(
                0u, gridUniforms, pixel.coarseHitPointMeters.xz, heroCellSpacingMeters, centerHeightAboveGround, 1.0,
                1.5, maximumMegablockRadiusMeters, megablockOccupancy, edgeBevelMeters,
                planetSeed ^ 0x4D454700u, heroPrimaryDistance);
        }
        if (abs(centerHeightAboveGround) < 3.4) {
            companionCells = captureSurfaceHexagonalFieldTierWithDistance2D(
                1u, gridUniforms, pixel.coarseHitPointMeters.xz + float2(3.1, 1.9), 5.2, centerHeightAboveGround, 1.0,
                0.90, 1.9, megablockOccupancy + 0.18, edgeBevelMeters, planetSeed ^ 0x424F5500u,
                companionPrimaryDistance);
        }
    }
    if (heroCells.activeCellCount == 0u && companionCells.activeCellCount == 0u) {
        commitSharpFallbackPrecomputeTag(visibilityPayloadTexture, resolvedSurfaceBuffer, pixel, fallbackPrecomputeTag);
        return;
    }

    float pass4BSignedDistanceMeters = baseSignedDistanceMeters;
    float creviceProximity = 0.0;
    float exposedBlockRockMask = 0.0;
    float blockAlbedoModulation = 1.0;
    float blockMineralTintBias = 0.0;

    // Precompute at most the 2 closest megablock descriptors across hero + companion combined (zero hashes in taps!).
    CachedMegablockDescriptor primaryBlock = (CachedMegablockDescriptor)0;
    CachedMegablockDescriptor secondaryBlock = (CachedMegablockDescriptor)0;
    {
        const float winningBlockDistance = min(heroPrimaryDistance, companionPrimaryDistance);
        const float gatedMegablockDistance = max(winningBlockDistance + megablockSinkMeters,
                                                 pass4BSignedDistanceMeters - maximumBoulderProtrusionMeters);
        const float centerApronRadiusMeters =
            computeGravitationalContactApronRadiusMeters(
                centerHeightAboveGround, slopeGradient, saturate(columnContext.macroCoupling.x), 0.42, 0.05) *
            smoothstep(0.0, 0.25, megablockGate);
        const float unioned =
            polynomialSmoothMin(pass4BSignedDistanceMeters, gatedMegablockDistance, max(centerApronRadiusMeters, 1.0e-4));
        // Only pixels actually on the protruding boulder surface (gatedMegablockDistance <= ~0.08 m) become exposed
        // rock; pixels sitting on the +0.55 m soil cap above a buried boulder shoulder remain untouched green turf!
        const float boulderSurfaceContact = 1.0 - smoothstep(0.01, 0.09, gatedMegablockDistance);
        const float blockDominance =
            smoothstep(0.01, 0.10, pass4BSignedDistanceMeters - unioned) * boulderSurfaceContact;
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
                    1.0, 1.5, maximumMegablockRadiusMeters, edgeBevelMeters, planetSeed ^ 0x4D454700u);
                if (companionCells.activeCellCount > 0u && (companionPrimaryDistance - heroPrimaryDistance) < 0.35) {
                    secondaryBlock = buildCachedMegablockDescriptor(
                        companionCells.primaryCellCoordinate, companionPlaneUnits, 5.2, centerHeightAboveGround, 1.0,
                        0.90, 1.9, edgeBevelMeters, planetSeed ^ 0x424F5500u);
                } else if (heroCells.activeCellCount >= 2u) {
                    secondaryBlock = buildCachedMegablockDescriptor(
                        heroCells.secondaryCellCoordinate, heroPlaneUnits, heroCellSpacingMeters,
                        centerHeightAboveGround, 1.0, 1.5, maximumMegablockRadiusMeters, edgeBevelMeters,
                        planetSeed ^ 0x4D454700u);
                }
            } else if (companionCells.activeCellCount > 0u) {
                primaryBlock = buildCachedMegablockDescriptor(
                    companionCells.primaryCellCoordinate, companionPlaneUnits, 5.2, centerHeightAboveGround, 1.0, 0.90,
                    1.9, edgeBevelMeters, planetSeed ^ 0x424F5500u);
                if (heroCells.activeCellCount > 0u && (heroPrimaryDistance - companionPrimaryDistance) < 0.35) {
                    secondaryBlock = buildCachedMegablockDescriptor(
                        heroCells.primaryCellCoordinate, heroPlaneUnits, heroCellSpacingMeters, centerHeightAboveGround,
                        1.0, 1.5, maximumMegablockRadiusMeters, edgeBevelMeters, planetSeed ^ 0x4D454700u);
                } else if (companionCells.activeCellCount >= 2u) {
                    secondaryBlock = buildCachedMegablockDescriptor(
                        companionCells.secondaryCellCoordinate, companionPlaneUnits, 5.2, centerHeightAboveGround, 1.0,
                        0.90, 1.9, edgeBevelMeters, planetSeed ^ 0x424F5500u);
                }
            }
        }
    }

    if (exposedBlockRockMask <= 0.02 || !primaryBlock.active) {
        commitSharpFallbackPrecomputeTag(visibilityPayloadTexture, resolvedSurfaceBuffer, pixel, fallbackPrecomputeTag);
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
    // Fade Newton projection smoothly to 0 across the [0.02..0.20] rock-apron collar for C^1 depth continuity.
    crossfadeWeight = lerp(1.0, crossfadeWeight, smoothstep(0.02, 0.20, exposedBlockRockMask));
    const float sampleDistanceX = evaluateFacetedTapDistanceMeters(
        float3(axisSign.x * gradientStepMeters, 0.0, 0.0), baseSignedDistanceMeters,
        terrainGradientXZ, inverseSlopeMagnitude, slopeGradient, fluidMask, primaryBlock, secondaryBlock,
        megablockSinkMeters, maximumBoulderProtrusionMeters, megablockGate, mantleTerms, stackWeight,
        carvingEnvelope);
    const float sampleDistanceY = evaluateFacetedTapDistanceMeters(
        float3(0.0, axisSign.y * gradientStepMeters, 0.0), baseSignedDistanceMeters,
        terrainGradientXZ, inverseSlopeMagnitude, slopeGradient, fluidMask, primaryBlock, secondaryBlock,
        megablockSinkMeters, maximumBoulderProtrusionMeters, megablockGate, mantleTerms, stackWeight,
        carvingEnvelope);
    const float sampleDistanceZ = evaluateFacetedTapDistanceMeters(
        float3(0.0, 0.0, axisSign.z * gradientStepMeters), baseSignedDistanceMeters,
        terrainGradientXZ, inverseSlopeMagnitude, slopeGradient, fluidMask, primaryBlock, secondaryBlock,
        megablockSinkMeters, maximumBoulderProtrusionMeters, megablockGate, mantleTerms, stackWeight,
        carvingEnvelope);
    finalizeSharpForwardDifferenceAndCommit(
        surfaceUniforms, visibilityPayloadTexture, visibilityDepthBuffer, resolvedSurfaceBuffer, pixel,
        centerDistanceMeters, float3(sampleDistanceX, sampleDistanceY, sampleDistanceZ), axisSign, gradientStepMeters,
        crossfadeWeight, creviceProximity, exposedBlockRockMask, blockAlbedoModulation, blockMineralTintBias,
        pass4BSignedDistanceMeters, 0.04, fallbackPrecomputeTag);
}
