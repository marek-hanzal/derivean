// VolumeStack Pass 4b orchestrator: combines ColumnarCoolingJoints, FacetedPolyhedralBlockField, and
// CollapsedPrismSegmentField with center caching, asymmetric gravitational contact aprons, and smooth SDF offset gating.
#pragma once

#include "sparse-sdf/VolumeStackFacetedCliffBlocks.slang"
#include "sparse-sdf/VolumeStackTerrainContacts.slang"

struct PrismaticAndMegablockCenterCache {
    bool useCachedCells;
    ColumnarCoolingFanWarpCache columnarFanWarpCache;
    FacetedCliffBlockCache facetedCliffCache;
    SurfaceCellPair2D collapsedSegmentCells;
};

struct PrismaticAndMegablockResult {
    float signedDistanceMeters;
    float creviceProximity;
    float exposedBlockRockMask;
    float blockAlbedoModulation;
    float blockMineralTintBias;
};

// Captures top-2 closest 2D staggered-hexagonal collapsed prism segment cells at hit point.
SurfaceCellPair2D captureCollapsedSegmentField2D(SparseSdfGridUniforms grid, float2 chartXZ, float cellSpacingMeters,
                                                 float heightAboveGroundMeters, float cosineSlope,
                                                 float columnRadiusMeters, uint seedSalt) {
    SurfaceCellPair2D capturedPair = makeEmptySurfaceCellPair2D();
    const float2 planeUnits = computeWorldLockedCoolingPlaneUnits(grid, chartXZ, cellSpacingMeters);
    const int baseRow = int(floor(planeUnits.y / 0.8660254));
    float primaryDistance = 1.6;
    float secondaryDistance = 1.6;
    [loop]
    for (int rowOffset = -1; rowOffset <= 1; ++rowOffset) {
        const int candidateRow = baseRow + rowOffset;
        const float rowOddShift = (candidateRow & 1) != 0 ? 0.5 : 0.0;
        const int rowBaseColumn = int(floor(planeUnits.x - rowOddShift));
        [loop]
        for (int columnOffset = -1; columnOffset <= 1; ++columnOffset) {
            const int2 candidate = int2(rowBaseColumn + columnOffset, candidateRow);
            const float candidateDistance = evaluateSurfaceAnchoredCollapsedSegmentCellMeters(
                candidate, planeUnits, cellSpacingMeters, heightAboveGroundMeters, cosineSlope, columnRadiusMeters,
                seedSalt);
            recordCloserSurfaceCell2D(candidate, candidateDistance, primaryDistance, secondaryDistance, capturedPair);
        }
    }
    return capturedPair;
}

// 2D staggered-hexagonal surface scatter evaluator for tumbled fallen prismatic column segments.
float evaluateCollapsedSegmentField2D(SparseSdfGridUniforms grid, float2 chartXZ, float cellSpacingMeters,
                                      float heightAboveGroundMeters, float cosineSlope, float columnRadiusMeters,
                                      uint seedSalt, bool useCachedCells, SurfaceCellPair2D cachedCells) {
    const float2 planeUnits = computeWorldLockedCoolingPlaneUnits(grid, chartXZ, cellSpacingMeters);
    float minimumDistance = 1.0e5;
    if (useCachedCells) {
        if (cachedCells.activeCellCount >= 1u) {
            minimumDistance = min(minimumDistance, evaluateSurfaceAnchoredCollapsedSegmentCellMeters(
                cachedCells.primaryCellCoordinate, planeUnits, cellSpacingMeters, heightAboveGroundMeters, cosineSlope,
                columnRadiusMeters, seedSalt));
        }
        if (cachedCells.activeCellCount >= 2u) {
            minimumDistance = min(minimumDistance, evaluateSurfaceAnchoredCollapsedSegmentCellMeters(
                cachedCells.secondaryCellCoordinate, planeUnits, cellSpacingMeters, heightAboveGroundMeters,
                cosineSlope, columnRadiusMeters, seedSalt));
        }
        return minimumDistance;
    }

    const int baseRow = int(floor(planeUnits.y / 0.8660254));
    [unroll]
    for (int rowOffset = -1; rowOffset <= 1; ++rowOffset) {
        const int candidateRow = baseRow + rowOffset;
        const float rowOddShift = (candidateRow & 1) != 0 ? 0.5 : 0.0;
        const int rowBaseColumn = int(floor(planeUnits.x - rowOddShift));
        [unroll]
        for (int columnOffset = -1; columnOffset <= 1; ++columnOffset) {
            const int2 candidate = int2(rowBaseColumn + columnOffset, candidateRow);
            minimumDistance = min(minimumDistance, evaluateSurfaceAnchoredCollapsedSegmentCellMeters(
                candidate, planeUnits, cellSpacingMeters, heightAboveGroundMeters, cosineSlope, columnRadiusMeters,
                seedSalt));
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
    const float baseVerticalDistanceMeters =
        (chartPointMeters.y - columnContext.elevationAndWater.x) * rsqrt(1.0 + slopeGradient * slopeGradient);

    const float facetedWeight = saturate(recipe.pass4FacetedAndMegablocks.x) * (1.0 - 0.85 * columnarWeight);
    if (facetedWeight > 1.0e-3 && slopeGradient > 0.24) {
        cache.facetedCliffCache = captureFacetedCliffBlockCache3D(
            grid, chartPointMeters, columnContext, clamp(recipe.pass4FacetedAndMegablocks.y, 2.2, 9.0));
    }

    const float debrisCover = saturate(columnContext.macroCoupling.y);
    if (columnarWeight > 0.15 && (slopeGradient < 0.85 || debrisCover > 0.05)) {
        cache.collapsedSegmentCells = captureCollapsedSegmentField2D(
            grid, chartPointMeters.xz + float2(1.7, -2.3), 3.4, baseVerticalDistanceMeters, 1.0,
            clamp(recipe.pass4ColumnarCooling.y, 0.25, 1.10), planetSeed ^ 0x53454700u);
    }

    cache.useCachedCells = true;
    return cache;
}

PrismaticAndMegablockResult evaluatePrismaticAndMegablockPass4B(
    SparseSdfGridUniforms grid, float3 chartPointMeters, float currentSignedDistanceMeters,
    GpuColumnContextCell columnContext, GpuGeologicalStackRecipe recipe, float bandACarvingEnvelope,
    float3 offsetFromCenterMeters, float2 terrainGradientXZ, PrismaticAndMegablockCenterCache cache,
    float baseSignedDistanceMeters = 1.0e6, float4 smoothedSlopeGateProfile = float4(-1.0, 0.0, 0.0, 0.0),
    bool suppressStandingColumnarSdf = false) {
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
    // Use 1-Lipschitz baseSignedDistanceMeters (with unit slope scale) instead of raw y - h(x, z) so embedded blocks
    // stay strictly Lipschitz-bounded even beside sheer vertical spire rims.
    const float localVerticalDistanceMeters =
        baseSignedDistanceMeters < 1.0e5
            ? baseSignedDistanceMeters
            : ((chartPointMeters.y - columnContext.elevationAndWater.x) * rsqrt(1.0 + slopeGradient * slopeGradient));
    const float smoothedCliffGate =
        smoothedSlopeGateProfile.x >= 0.0 ? smoothedSlopeGateProfile.x : smoothstep(0.28, 1.05, slopeGradient);
    const float smoothedTalusGate =
        smoothedSlopeGateProfile.x >= 0.0
            ? smoothedSlopeGateProfile.z
            : (smoothstep(0.16, 0.44, slopeGradient) * (1.0 - smoothstep(0.55, 1.15, slopeGradient)));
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
            if (suppressStandingColumnarSdf) {
                // Hybrid archetype SDF substrate handoff: recess smooth underlying bedrock hillslope cleanly beneath
                // the lowest stepped column crowns so sharp procedural GPU prismatic column meshlets (Channel 2) emerge
                // from solid earth with zero 12.5 cm voxel halos poking through 2-4 cm joints or beveled rims.
                const float stepSpacingMeters = clamp(recipe.pass4ColumnarCooling.w, 0.65, 2.8);
                const float nearSurfaceFade = 1.0 - smoothstep(5.0, 10.0, abs(sculptedDistanceMeters));
                const float substrateRecessMeters =
                    (0.34 * stepSpacingMeters * 1.85 + 0.36) * activeColumnarWeight * nearSurfaceFade;
                sculptedDistanceMeters += substrateRecessMeters;
            } else {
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
    }

    const float facetedGate = saturate(recipe.pass4FacetedAndMegablocks.x) * (1.0 - 0.85 * columnarWeight) *
                              smoothedCliffGate * (1.0 - 0.75 * activeGlacialIceMask) * dryActiveWeight;
    if (facetedGate > 1.0e-3 && abs(sculptedDistanceMeters) < 6.5) {
        sculptedDistanceMeters = evaluateFacetedCliffBlocks3D(
            grid, chartPointMeters, sculptedDistanceMeters, columnContext,
            clamp(recipe.pass4FacetedAndMegablocks.y, 2.2, 9.0), edgeBevelMeters, facetedGate, planetSeed,
            cache.facetedCliffCache, result.creviceProximity, result.exposedBlockRockMask, result.blockAlbedoModulation,
            result.blockMineralTintBias);
    }

    // Broken tumbled 6-sided prismatic column segments resting on gentle-to-moderate columnar base talus aprons.
    const float talusFootGate = max(smoothedTalusGate, 0.50 * debrisCover);
    const float collapsedSegmentGate = smoothstep(0.15, 0.65, columnarWeight) * talusFootGate * dryActiveWeight;
    if (collapsedSegmentGate > 1.0e-3 && abs(sculptedDistanceMeters) < 5.0) {
        const float segmentDistance = evaluateCollapsedSegmentField2D(
            grid, chartPointMeters.xz + float2(1.7, -2.3), 3.4, localVerticalDistanceMeters, 1.0,
            clamp(recipe.pass4ColumnarCooling.y, 0.25, 1.10), planetSeed ^ 0x53454700u, cache.useCachedCells,
            cache.collapsedSegmentCells);
        const float segmentOuterFade = 1.0 - smoothstep(2.4, 4.8, abs(sculptedDistanceMeters));
        const float segmentGateFade = smoothstep(0.0, 0.35, collapsedSegmentGate);
        const float gatedSegmentDistance = max(segmentDistance + (1.0 - segmentGateFade) * 2.4,
                                               sculptedDistanceMeters - 1.8 * segmentOuterFade * segmentGateFade);
        const float segmentApronRadiusMeters =
            computeGravitationalContactApronRadiusMeters(
                localVerticalDistanceMeters, slopeGradient, saturate(columnContext.macroCoupling.x), 0.24, 0.045) *
            smoothstep(0.0, 0.25, collapsedSegmentGate);
        const float unioned =
            polynomialSmoothMin(sculptedDistanceMeters, gatedSegmentDistance, max(segmentApronRadiusMeters, 1.0e-4));
        const float segmentDominance = smoothstep(0.01, 0.08, sculptedDistanceMeters - unioned);
        result.exposedBlockRockMask = max(result.exposedBlockRockMask, segmentDominance);
        result.blockAlbedoModulation = lerp(result.blockAlbedoModulation, 1.06, segmentDominance);
        sculptedDistanceMeters = unioned;
    }

    result.signedDistanceMeters = sculptedDistanceMeters;
    return result;
}
