// Cohesive VolumeStack Pass 4b orchestrator (270 lines): combines ColumnarCoolingJoints, FacetedPolyhedralBlockField,
// 2D surface-anchored multi-tier EmbeddedFacetedMegablockField (2-10 m), and CollapsedPrismSegmentField with center
// caching, asymmetric gravitational contact aprons, and smooth SDF offset gating (zero Band A<->B seams).
#pragma once

#include "sparse-sdf/VolumeStackFacetedCliffBlocks.slang"
#include "sparse-sdf/VolumeStackTerrainContacts.slang"

struct PrismaticAndMegablockCenterCache {
    bool useCachedCells;
    ColumnarCoolingFanWarpCache columnarFanWarpCache;
    FacetedCliffBlockCache facetedCliffCache;
    SurfaceCellPair2D heroMegablockCells;
    SurfaceCellPair2D companionBoulderCells;
    SurfaceCellPair2D collapsedSegmentCells;
};

struct PrismaticAndMegablockResult {
    float signedDistanceMeters;
    float creviceProximity;
    float exposedBlockRockMask;
    float blockAlbedoModulation;
    float blockMineralTintBias;
};

// Captures top-2 closest 2D staggered-hexagonal surface cells at hit point and returns primary distance.
SurfaceCellPair2D captureSurfaceHexagonalFieldTierWithDistance2D(uint tierKind, SparseSdfGridUniforms grid,
                                                                 float2 chartXZ, float cellSpacingMeters,
                                                                 float heightAboveGroundMeters, float cosineSlope,
                                                                 float minimumRadiusMeters, float maximumRadiusMeters,
                                                                 float occupancyThreshold, float edgeBevelMeters,
                                                                 uint seedSalt, out float primaryDistanceMetersOut) {
    SurfaceCellPair2D capturedPair = makeEmptySurfaceCellPair2D();
    const float2 planeUnits = computeWorldLockedCoolingPlaneUnits(grid, chartXZ, cellSpacingMeters);
    const int2 baseCell = resolveStaggeredHexagonalBaseCell2D(planeUnits);
    float primaryDistance = 1.6;
    float secondaryDistance = 1.6;
    [loop]
    for (int rowOffset = -1; rowOffset <= 1; ++rowOffset) {
        [loop]
        for (int columnOffset = -1; columnOffset <= 1; ++columnOffset) {
            const int2 candidate = baseCell + int2(columnOffset, rowOffset);
            const float candidateDistance = dispatchSurfaceHexagonalPrimitive2D(
                tierKind, candidate, planeUnits, cellSpacingMeters, heightAboveGroundMeters, cosineSlope,
                minimumRadiusMeters, maximumRadiusMeters, occupancyThreshold, edgeBevelMeters, seedSalt);
            recordCloserSurfaceCell2D(candidate, candidateDistance, primaryDistance, secondaryDistance, capturedPair);
        }
    }
    primaryDistanceMetersOut = capturedPair.activeCellCount > 0u ? primaryDistance : 1.0e5;
    return capturedPair;
}

SurfaceCellPair2D captureSurfaceHexagonalFieldTier2D(uint tierKind, SparseSdfGridUniforms grid, float2 chartXZ,
                                                     float cellSpacingMeters, float heightAboveGroundMeters,
                                                     float cosineSlope, float minimumRadiusMeters,
                                                     float maximumRadiusMeters, float occupancyThreshold,
                                                     float edgeBevelMeters, uint seedSalt) {
    float unusedPrimaryDistance = 1.0e5;
    return captureSurfaceHexagonalFieldTierWithDistance2D(
        tierKind, grid, chartXZ, cellSpacingMeters, heightAboveGroundMeters, cosineSlope, minimumRadiusMeters,
        maximumRadiusMeters, occupancyThreshold, edgeBevelMeters, seedSalt, unusedPrimaryDistance);
}

// Unified 2D staggered-hexagonal surface scatter evaluator for megablocks (tiers 0/1) and fallen prism logs (tier 2).
float evaluateSurfaceHexagonalFieldTier2D(uint tierKind, SparseSdfGridUniforms grid, float2 chartXZ,
                                          float cellSpacingMeters, float heightAboveGroundMeters, float cosineSlope,
                                          float minimumRadiusMeters, float maximumRadiusMeters,
                                          float occupancyThreshold, float edgeBevelMeters, uint seedSalt,
                                          bool useCachedCells, SurfaceCellPair2D cachedCells) {
    const float2 planeUnits = computeWorldLockedCoolingPlaneUnits(grid, chartXZ, cellSpacingMeters);
    float minimumDistance = 1.0e5;
    if (useCachedCells) {
        if (cachedCells.activeCellCount >= 1u) {
            minimumDistance = min(minimumDistance, dispatchSurfaceHexagonalPrimitive2D(
                tierKind, cachedCells.primaryCellCoordinate, planeUnits, cellSpacingMeters, heightAboveGroundMeters,
                cosineSlope, minimumRadiusMeters, maximumRadiusMeters, occupancyThreshold, edgeBevelMeters, seedSalt));
        }
        if (cachedCells.activeCellCount >= 2u) {
            minimumDistance = min(minimumDistance, dispatchSurfaceHexagonalPrimitive2D(
                tierKind, cachedCells.secondaryCellCoordinate, planeUnits, cellSpacingMeters, heightAboveGroundMeters,
                cosineSlope, minimumRadiusMeters, maximumRadiusMeters, occupancyThreshold, edgeBevelMeters, seedSalt));
        }
        return minimumDistance;
    }

    const int2 baseCell = resolveStaggeredHexagonalBaseCell2D(planeUnits);
    [unroll]
    for (int rowOffset = -1; rowOffset <= 1; ++rowOffset) {
        [unroll]
        for (int columnOffset = -1; columnOffset <= 1; ++columnOffset) {
            const int2 candidate = baseCell + int2(columnOffset, rowOffset);
            minimumDistance = min(minimumDistance, dispatchSurfaceHexagonalPrimitive2D(
                tierKind, candidate, planeUnits, cellSpacingMeters, heightAboveGroundMeters, cosineSlope,
                minimumRadiusMeters, maximumRadiusMeters, occupancyThreshold, edgeBevelMeters, seedSalt));
        }
    }
    return minimumDistance;
}

PrismaticAndMegablockCenterCache preparePrismaticAndMegablockCenterCache3D(
    SparseSdfGridUniforms grid, float3 chartPointMeters, GpuColumnContextCell columnContext,
    GpuGeologicalStackRecipe recipe, bool captureWinningCells) {
    PrismaticAndMegablockCenterCache cache;
    cache.useCachedCells = false;
    cache.columnarFanWarpCache = makeEmptyColumnarCoolingFanWarpCache();
    cache.facetedCliffCache = makeEmptyFacetedCliffBlockCache();
    cache.heroMegablockCells = makeEmptySurfaceCellPair2D();
    cache.companionBoulderCells = makeEmptySurfaceCellPair2D();
    cache.collapsedSegmentCells = makeEmptySurfaceCellPair2D();

    const float columnarWeight = saturate(recipe.pass4ColumnarCooling.x);
    if (columnarWeight > 1.0e-3) {
        cache.columnarFanWarpCache = evaluateColumnarCoolingFanWarpCache(grid, chartPointMeters, recipe);
    }
    if (!captureWinningCells || saturate(columnContext.macroCoupling.x) >= 0.95) {
        cache.useCachedCells = captureWinningCells;
        return cache;
    }

    const uint planetSeed =
        uint(grid.anchorWorldWholeMetersAndSeedLow.w) ^ asuint(grid.anchorWorldFractionAndSeedHigh.w);
    const float slopeGradient = max(columnContext.elevationAndWater.w, 0.0);
    const float cosineSlope = rsqrt(1.0 + min(slopeGradient, 2.0) * min(slopeGradient, 2.0));
    const float heightAboveGround = chartPointMeters.y - columnContext.elevationAndWater.x;
    const float edgeBevelMeters = clamp(recipe.pass4And5Talus.y, 0.02, 0.14);

    const float facetedWeight = saturate(recipe.pass4FacetedAndMegablocks.x) * (1.0 - 0.85 * columnarWeight);
    if (facetedWeight > 1.0e-3 && slopeGradient > 0.36) {
        cache.facetedCliffCache = captureFacetedCliffBlockCache3D(
            grid, chartPointMeters, columnContext, clamp(recipe.pass4FacetedAndMegablocks.y, 2.2, 9.0));
    }

    const float megablockWeight = saturate(recipe.pass4FacetedAndMegablocks.z) * (1.0 - 0.75 * columnarWeight);
    if (megablockWeight > 1.0e-3 && slopeGradient < 1.48) {
        const float maximumRadiusMeters = clamp(recipe.pass4FacetedAndMegablocks.w, 2.0, 4.8);
        const float occupancy = lerp(0.58, 0.36, megablockWeight);
        cache.heroMegablockCells = captureSurfaceHexagonalFieldTier2D(
            0u, grid, chartPointMeters.xz, clamp(maximumRadiusMeters * 1.95, 7.6, 9.6), heightAboveGround, cosineSlope,
            1.5, maximumRadiusMeters, occupancy, edgeBevelMeters, planetSeed ^ 0x4D454700u);
        cache.companionBoulderCells = captureSurfaceHexagonalFieldTier2D(
            1u, grid, chartPointMeters.xz + float2(3.1, 1.9), 5.2, heightAboveGround, cosineSlope, 0.90, 1.9,
            occupancy + 0.18, edgeBevelMeters, planetSeed ^ 0x424F5500u);
    }

    const float debrisCover = saturate(columnContext.macroCoupling.y);
    if (columnarWeight > 0.15 && (slopeGradient < 0.76 || debrisCover > 0.05)) {
        cache.collapsedSegmentCells = captureSurfaceHexagonalFieldTier2D(
            2u, grid, chartPointMeters.xz + float2(1.7, -2.3), 3.4, heightAboveGround, cosineSlope, 0.28,
            clamp(recipe.pass4ColumnarCooling.y, 0.25, 1.10), 0.30, 0.014, planetSeed ^ 0x53454700u);
    }

    cache.useCachedCells = true;
    return cache;
}

PrismaticAndMegablockResult evaluatePrismaticAndMegablockPass4B(
    SparseSdfGridUniforms grid, float3 chartPointMeters, float currentSignedDistanceMeters,
    GpuColumnContextCell columnContext, GpuGeologicalStackRecipe recipe, float bandACarvingEnvelope,
    float3 offsetFromCenterMeters, float2 terrainGradientXZ, PrismaticAndMegablockCenterCache cache) {
    PrismaticAndMegablockResult result;
    result.signedDistanceMeters = currentSignedDistanceMeters;
    result.creviceProximity = 0.0;
    result.exposedBlockRockMask = 0.0;
    result.blockAlbedoModulation = 1.0;
    result.blockMineralTintBias = 0.0;

    const float dryActiveWeight =
        saturate(columnContext.gatesAndExposure.z) * bandACarvingEnvelope * (1.0 - saturate(columnContext.macroCoupling.x));
    if (dryActiveWeight <= 1.0e-3 || abs(currentSignedDistanceMeters) > 10.5) {
        return result;
    }

    const uint planetSeed =
        uint(grid.anchorWorldWholeMetersAndSeedLow.w) ^ asuint(grid.anchorWorldFractionAndSeedHigh.w);
    const float slopeGradient = max(columnContext.elevationAndWater.w, 0.0);
    const float cosineSlope = rsqrt(1.0 + min(slopeGradient, 2.0) * min(slopeGradient, 2.0));
    const float heightAboveGround = chartPointMeters.y - columnContext.elevationAndWater.x;
    const float debrisCover = saturate(columnContext.macroCoupling.y);
    // Gate glacial suppression strictly by active cold ice thickness (macroCoupling.z defaults to 1.0 on dry land!).
    const float iceColdGate = 1.0 - smoothstep(270.0, 276.0, columnContext.tectonicAndClimate.z);
    const float activeGlacialIceMask =
        smoothstep(0.05, 0.55, max(recipe.pass5Cryosphere.y, 0.0) * saturate(columnContext.macroCoupling.z)) *
        iceColdGate;
    const float edgeBevelMeters = clamp(recipe.pass4And5Talus.y, 0.02, 0.14);
    float sculptedDistanceMeters = currentSignedDistanceMeters;

    const float columnarWeight = saturate(recipe.pass4ColumnarCooling.x);
    if (columnarWeight > 1.0e-3) {
        const float standingColumnSlopeMask = smoothstep(0.06, 0.24, slopeGradient);
        const float activeColumnarWeight = columnarWeight * dryActiveWeight * standingColumnSlopeMask;
        if (activeColumnarWeight > 1.0e-3) {
            float columnarCrevice = 0.0;
            float exposedColumnMask = 0.0;
            float columnAlbedoModulation = 1.0;
            float columnMineralTint = 0.0;
            sculptedDistanceMeters = evaluateColumnarCoolingJoints3D(
                grid, chartPointMeters, sculptedDistanceMeters, columnContext, recipe, cache.columnarFanWarpCache,
                offsetFromCenterMeters, terrainGradientXZ, activeColumnarWeight, columnarCrevice, exposedColumnMask,
                columnAlbedoModulation, columnMineralTint);
            result.creviceProximity = max(result.creviceProximity, columnarCrevice);
            result.exposedBlockRockMask = max(result.exposedBlockRockMask, exposedColumnMask);
            result.blockAlbedoModulation = columnAlbedoModulation;
            result.blockMineralTintBias = columnMineralTint;
        }
    }

    const float facetedGate = saturate(recipe.pass4FacetedAndMegablocks.x) * (1.0 - 0.85 * columnarWeight) *
                              smoothstep(0.40, 0.82, slopeGradient) * (1.0 - 0.75 * activeGlacialIceMask) *
                              dryActiveWeight;
    if (facetedGate > 1.0e-3 && abs(sculptedDistanceMeters) < 6.5) {
        sculptedDistanceMeters = evaluateFacetedCliffBlocks3D(
            grid, chartPointMeters, sculptedDistanceMeters, columnContext,
            clamp(recipe.pass4FacetedAndMegablocks.y, 2.2, 9.0), edgeBevelMeters, facetedGate, planetSeed,
            cache.facetedCliffCache, result.creviceProximity, result.exposedBlockRockMask, result.blockAlbedoModulation,
            result.blockMineralTintBias);
    }

    // Grounded 2-10 m faceted rock megablocks embedded 35-55% into valley floors, gentle aprons, and talus slopes.
    const float megablockWeight = saturate(recipe.pass4FacetedAndMegablocks.z) * (1.0 - 0.75 * columnarWeight);
    const float megablockSlopeBand = 1.0 - smoothstep(0.65, 1.45, slopeGradient);
    const float megablockGate =
        megablockWeight * megablockSlopeBand * (1.0 - 0.85 * activeGlacialIceMask) * dryActiveWeight;
    if (megablockGate > 1.0e-3 && abs(sculptedDistanceMeters) < 8.5) {
        const float maximumRadiusMeters = clamp(recipe.pass4FacetedAndMegablocks.w, 2.0, 4.8);
        const float occupancy = lerp(0.58, 0.36, megablockWeight);
        const float heroDistance = evaluateSurfaceHexagonalFieldTier2D(
            0u, grid, chartPointMeters.xz, clamp(maximumRadiusMeters * 1.95, 7.6, 9.6), heightAboveGround, cosineSlope,
            1.5, maximumRadiusMeters, occupancy, edgeBevelMeters, planetSeed ^ 0x4D454700u,
            cache.useCachedCells, cache.heroMegablockCells);
        const float companionDistance = evaluateSurfaceHexagonalFieldTier2D(
            1u, grid, chartPointMeters.xz + float2(3.1, 1.9), 5.2, heightAboveGround, cosineSlope, 0.90, 1.9,
            occupancy + 0.18, edgeBevelMeters, planetSeed ^ 0x424F5500u, cache.useCachedCells,
            cache.companionBoulderCells);
        const float megablockSinkFactor = 1.0 - smoothstep(0.02, 0.34, megablockGate);
        const float gatedMegablockDistance = min(heroDistance, companionDistance) + megablockSinkFactor * 3.2;
        const float contactApronRadiusMeters = computeGravitationalContactApronRadiusMeters(
            heightAboveGround, slopeGradient, saturate(columnContext.macroCoupling.x), 0.42, 0.05);
        const float unioned =
            polynomialSmoothMin(sculptedDistanceMeters, gatedMegablockDistance, contactApronRadiusMeters);
        const float blockDominance = smoothstep(0.01, 0.10, sculptedDistanceMeters - unioned);
        result.exposedBlockRockMask = max(result.exposedBlockRockMask, blockDominance);
        result.blockAlbedoModulation = lerp(result.blockAlbedoModulation, 1.08, blockDominance);
        result.blockMineralTintBias = lerp(result.blockMineralTintBias, -0.14, blockDominance);
        sculptedDistanceMeters = unioned;
    }

    // Broken tumbled 6-sided prismatic column segments resting on gentle-to-moderate columnar base talus aprons.
    const float talusFootGate =
        max(smoothstep(0.04, 0.16, slopeGradient) * (1.0 - smoothstep(0.48, 0.78, slopeGradient)), 0.50 * debrisCover);
    const float collapsedSegmentGate = smoothstep(0.15, 0.65, columnarWeight) * talusFootGate * dryActiveWeight;
    if (collapsedSegmentGate > 1.0e-3 && abs(sculptedDistanceMeters) < 5.0) {
        const float segmentDistance = evaluateSurfaceHexagonalFieldTier2D(
            2u, grid, chartPointMeters.xz + float2(1.7, -2.3), 3.4, heightAboveGround, cosineSlope, 0.28,
            clamp(recipe.pass4ColumnarCooling.y, 0.25, 1.10), 0.30, 0.014, planetSeed ^ 0x53454700u,
            cache.useCachedCells, cache.collapsedSegmentCells);
        const float segmentSinkFactor = 1.0 - smoothstep(0.02, 0.35, collapsedSegmentGate);
        const float gatedSegmentDistance = segmentDistance + segmentSinkFactor * 3.5;
        const float segmentApronRadiusMeters = computeGravitationalContactApronRadiusMeters(
            heightAboveGround, slopeGradient, saturate(columnContext.macroCoupling.x), 0.24, 0.045);
        const float unioned =
            polynomialSmoothMin(sculptedDistanceMeters, gatedSegmentDistance, segmentApronRadiusMeters);
        const float segmentDominance = smoothstep(0.01, 0.08, sculptedDistanceMeters - unioned);
        result.exposedBlockRockMask = max(result.exposedBlockRockMask, segmentDominance);
        result.blockAlbedoModulation = lerp(result.blockAlbedoModulation, 1.06, segmentDominance);
        sculptedDistanceMeters = unioned;
    }

    result.signedDistanceMeters = sculptedDistanceMeters;
    return result;
}
