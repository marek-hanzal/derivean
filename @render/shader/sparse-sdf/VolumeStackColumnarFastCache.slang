// Cohesive Pass 4b fast columnar sharp-feature cache (367 lines): captures 7-cell staggered-hexagonal Voronoi star
// neighbors and zero-hash collapsed-segment descriptors ONCE at the hit point so Pass 1c-A normal taps evaluate with
// zero Voronoi search loops, zero hashes, and zero world-anchor operations.
#pragma once

#include "sparse-sdf/VolumeStackPrismaticAndMegablocks.slang"

struct CachedColumnarNeighborPlane {
    float2 midpointCenterUnits;
    float2 edgeNormalUnit;
    float wallScaleMeters;
    float2 neighborCenterUnits;
    float neighborTierOffsetMeters;
};

struct ColumnarCoolingTetrahedronCache {
    bool active;
    bool hasSecondNeighbor;
    bool hasThirdNeighbor;
    float cellSpacingMeters;
    float inverseCellSpacingMeters;
    float stepSpacingMeters;
    float jointHalfWidthMeters;
    float columnEdgeBevelMeters;
    float2 centerCoolingCoordinate;
    float2 winningCenterUnits;
    float winningTierOffsetMeters;
    float winningCrossPhase;
    CachedColumnarNeighborPlane neighborZero;
    CachedColumnarNeighborPlane neighborOne;
    CachedColumnarNeighborPlane neighborTwo;
};

struct CachedCollapsedSegmentDescriptor {
    bool active;
    float3 centerLocalOffsetMeters;
    float3 axisX;
    float3 axisY;
    float3 axisZ;
    float apothemRadiusMeters;
    float halfLengthMeters;
    float cosineSlope;
};

CachedCollapsedSegmentDescriptor buildCachedCollapsedSegmentDescriptor(int2 cellCoordinate, float2 centerPlaneUnits,
                                                                       float cellSpacingMeters,
                                                                       float centerHeightAboveGround,
                                                                       float cosineSlope, float columnRadiusMeters,
                                                                       uint seedSalt) {
    CachedCollapsedSegmentDescriptor descriptor = (CachedCollapsedSegmentDescriptor)0;
    descriptor.active = true;
    const float2 centerUnits = computeSurfaceStaggeredHexagonalCenterUnits(cellCoordinate, seedSalt ^ 0x17u);
    const float2 horizontalOffsetMeters = (centerPlaneUnits - centerUnits) * cellSpacingMeters;
    descriptor.apothemRadiusMeters = clamp(
        columnRadiusMeters * lerp(0.62, 0.90,
                                  hashPrismaticCellUnitFloat(int3(cellCoordinate.x, 73, cellCoordinate.y),
                                                             seedSalt ^ 0x41u)),
        0.36, 0.76);
    descriptor.halfLengthMeters =
        lerp(1.05, 2.25, hashPrismaticCellUnitFloat(int3(cellCoordinate.x, 79, cellCoordinate.y), seedSalt ^ 0x42u));
    const float embedOffsetMeters = lerp(0.32, 0.68,
                                         hashPrismaticCellUnitFloat(int3(cellCoordinate.x, 83, cellCoordinate.y),
                                                                    seedSalt ^ 0x43u)) *
                                    descriptor.apothemRadiusMeters;
    descriptor.centerLocalOffsetMeters =
        float3(horizontalOffsetMeters.x, centerHeightAboveGround - embedOffsetMeters, horizontalOffsetMeters.y);
    const float azimuthRadians =
        hashPrismaticCellUnitFloat(int3(cellCoordinate.x, 89, cellCoordinate.y), seedSalt ^ 0x44u) * 6.2831853;
    const float pitchSlope =
        (hashPrismaticCellUnitFloat(int3(cellCoordinate.x, 97, cellCoordinate.y), seedSalt ^ 0x45u) - 0.5) * 0.42;
    float sineAzimuth;
    float cosineAzimuth;
    sincos(azimuthRadians, sineAzimuth, cosineAzimuth);
    descriptor.axisZ = normalize(float3(cosineAzimuth, pitchSlope, sineAzimuth));
    descriptor.axisX = buildSafeOrthonormalTangent(descriptor.axisZ, float3(0.0, 1.0, 0.0));
    descriptor.axisY = cross(descriptor.axisZ, descriptor.axisX);
    descriptor.cosineSlope = cosineSlope;
    return descriptor;
}

float evaluateCachedCollapsedSegmentDescriptorMeters(CachedCollapsedSegmentDescriptor descriptor,
                                                     float3 tapDeltaRelativeToGroundMeters) {
    const float3 localPoint = descriptor.centerLocalOffsetMeters + tapDeltaRelativeToGroundMeters;
    const float3 prismLocalPoint = float3(dot(localPoint, descriptor.axisX), dot(localPoint, descriptor.axisY),
                                          dot(localPoint, descriptor.axisZ));
    return (evaluateHexagonalPrismSignedDistanceMeters(prismLocalPoint, descriptor.apothemRadiusMeters,
                                                       descriptor.halfLengthMeters) -
            0.014) *
           descriptor.cosineSlope;
}

float captureColumnarCoolingTetrahedronCache(SparseSdfGridUniforms grid, float3 chartPointMeters,
                                             float currentSignedDistanceMeters, GpuColumnContextCell columnContext,
                                             GpuGeologicalStackRecipe recipe, ColumnarCoolingFanWarpCache fanWarpCache,
                                             float2 terrainGradientXZ, float activeWeight,
                                             out ColumnarCoolingTetrahedronCache tetrahedronCacheOut,
                                             out float jointCreviceProximityOut, out float exposedColumnMaskOut,
                                             out float blockAlbedoModulationOut, out float blockMineralTintBiasOut) {
    tetrahedronCacheOut = (ColumnarCoolingTetrahedronCache)0;
    tetrahedronCacheOut.active = false;
    jointCreviceProximityOut = 0.0;
    exposedColumnMaskOut = 0.0;
    blockAlbedoModulationOut = 1.0;
    blockMineralTintBiasOut = 0.0;
    if (activeWeight <= 1.0e-3 || abs(currentSignedDistanceMeters) > 10.5) {
        return currentSignedDistanceMeters;
    }

    const float cellRadiusMeters = clamp(recipe.pass4ColumnarCooling.y, 0.25, 1.10);
    const float cellSpacingMeters = cellRadiusMeters * 1.94;
    const float inverseCellSpacingMeters = 1.0 / max(cellSpacingMeters, 0.20);
    const float stepSpacingMeters = clamp(recipe.pass4ColumnarCooling.w, 0.65, 2.8);
    const float2 columnAxisTiltXZ = clamp(
        -float2(fanWarpCache.displacementGradientEast.y, fanWarpCache.displacementGradientSouth.y),
        float2(-0.55, -0.55), float2(0.55, 0.55));
    const float cosineTilt = rsqrt(1.0 + dot(columnAxisTiltXZ, columnAxisTiltXZ));
    const float2 coolingCoordinate = computeWorldLockedCoolingPlaneUnits(
        grid, chartPointMeters.xz + fanWarpCache.centerDisplacementXZ, cellSpacingMeters);

    const float hexagonalRowHeight = 0.8660254;
    const int baseRow = int(floor(coolingCoordinate.y / hexagonalRowHeight));
    const float baseOddShift = (baseRow & 1) != 0 ? 0.5 : 0.0;
    const int baseColumn = int(floor(coolingCoordinate.x - baseOddShift));
    const uint planetSeed =
        uint(grid.anchorWorldWholeMetersAndSeedLow.w) ^ asuint(grid.anchorWorldFractionAndSeedHigh.w);

    // 7-cell staggered-hexagonal Voronoi star (base cell + its 6 exact hexagonal neighbors): covers 100% of winning
    // cells under +-0.16 jitter and caches all 6 neighbor centers so Loop 2 skips re-hashing on ~85% of pixels.
    const int baseDiagonalShift = (baseRow & 1) != 0 ? 0 : -1;
    const int2 baseCell = int2(baseColumn, baseRow);
    const int2 baseHexagonalOffsets[6] = {
        int2(-1, 0),
        int2(1, 0),
        int2(baseDiagonalShift, -1),
        int2(baseDiagonalShift + 1, -1),
        int2(baseDiagonalShift, 1),
        int2(baseDiagonalShift + 1, 1),
    };
    const float2 baseCenterUnits = computeHexagonalSeedCenterUnits(baseCell, planetSeed);
    int2 winningCell = baseCell;
    float2 winningCenterUnits = baseCenterUnits;
    float2 winningDeltaUnits = baseCenterUnits - coolingCoordinate;
    float winningDistanceSquared = dot(winningDeltaUnits, winningDeltaUnits);
    float2 cachedBaseNeighborCenters[6];
    [loop]
    for (uint starIndex = 0u; starIndex < 6u; ++starIndex) {
        const int2 candidateCell = baseCell + baseHexagonalOffsets[starIndex];
        const float2 centerUnits = computeHexagonalSeedCenterUnits(candidateCell, planetSeed);
        cachedBaseNeighborCenters[starIndex] = centerUnits;
        const float2 deltaUnits = centerUnits - coolingCoordinate;
        const float distanceSquared = dot(deltaUnits, deltaUnits);
        if (distanceSquared < winningDistanceSquared) {
            winningDistanceSquared = distanceSquared;
            winningCell = candidateCell;
            winningCenterUnits = centerUnits;
            winningDeltaUnits = deltaUnits;
        }
    }
    const bool winningIsBaseCell = all(winningCell == baseCell);

    const float solidBedElevationMeters = columnContext.elevationAndWater.x;
    const float slopeGradient = max(columnContext.elevationAndWater.w, 0.0);
    const float jointHalfWidthMeters = clamp(cellRadiusMeters * 0.030, 0.010, 0.022);
    const float columnEdgeBevelMeters = clamp(recipe.pass4And5Talus.y * 0.20, 0.006, 0.035);

    float closestEdgeMeters = 1.0e6;
    float secondEdgeMeters = 1.0e6;
    float minimumNeighborPrismMeters = 1.0e6;
    int2 closestVisualCell = winningCell;
    int2 wallZeroCell = winningCell;
    int2 wallOneCell = winningCell;
    float closestVisualCapMinusWall = 0.0;
    CachedColumnarNeighborPlane wallZero = (CachedColumnarNeighborPlane)0;
    CachedColumnarNeighborPlane wallOne = (CachedColumnarNeighborPlane)0;
    CachedColumnarNeighborPlane prismBest = (CachedColumnarNeighborPlane)0;

    const int diagonalColumnShift = (winningCell.y & 1) != 0 ? 0 : -1;
    const int2 hexagonalNeighborOffsets[6] = {
        int2(-1, 0),
        int2(1, 0),
        int2(diagonalColumnShift, -1),
        int2(diagonalColumnShift + 1, -1),
        int2(diagonalColumnShift, 1),
        int2(diagonalColumnShift + 1, 1),
    };
    [loop]
    for (uint neighborIndex = 0u; neighborIndex < 6u; ++neighborIndex) {
        const int2 neighborCell = winningCell + hexagonalNeighborOffsets[neighborIndex];
        const float2 neighborCenterUnits =
            winningIsBaseCell ? cachedBaseNeighborCenters[neighborIndex]
                              : computeHexagonalSeedCenterUnits(neighborCell, planetSeed);
        const float2 neighborDeltaUnits = neighborCenterUnits - coolingCoordinate;
        const float2 edgeAxisUnits = neighborCenterUnits - winningCenterUnits;
        const float2 edgeNormalUnit = edgeAxisUnits / max(length(edgeAxisUnits), 1.0e-5);
        const float3 bisectorGradientChart =
            float3(edgeNormalUnit.x, 0.0, edgeNormalUnit.y) +
            edgeNormalUnit.x * fanWarpCache.displacementGradientEast +
            edgeNormalUnit.y * fanWarpCache.displacementGradientSouth;
        const float wallScaleMeters =
            cellSpacingMeters * rsqrt(max(dot(bisectorGradientChart, bisectorGradientChart), 0.25));
        const float2 midpointCenterUnits = 0.5 * (winningCenterUnits + neighborCenterUnits);
        const float bisectorDistanceMeters = dot(midpointCenterUnits - coolingCoordinate, edgeNormalUnit) * wallScaleMeters;
        const float neighborTierHash =
            hashPrismaticCellUnitFloat(int3(neighborCell.x, 37, neighborCell.y), planetSeed ^ 0x53544550u);
        const float neighborTierOffsetMeters = (floor(neighborTierHash * 6.0) * 0.20 - 0.24) * stepSpacingMeters * 1.85;

        CachedColumnarNeighborPlane plane;
        plane.midpointCenterUnits = midpointCenterUnits;
        plane.edgeNormalUnit = edgeNormalUnit;
        plane.wallScaleMeters = wallScaleMeters;
        plane.neighborCenterUnits = neighborCenterUnits;
        plane.neighborTierOffsetMeters = neighborTierOffsetMeters;

        if (bisectorDistanceMeters < closestEdgeMeters) {
            secondEdgeMeters = closestEdgeMeters;
            wallOne = wallZero;
            wallOneCell = wallZeroCell;
            closestEdgeMeters = bisectorDistanceMeters;
            wallZero = plane;
            wallZeroCell = neighborCell;
        } else if (bisectorDistanceMeters < secondEdgeMeters) {
            secondEdgeMeters = bisectorDistanceMeters;
            wallOne = plane;
            wallOneCell = neighborCell;
        }

        float unusedAxial = 0.0;
        const float neighborCapMeters = evaluateCachedPerpendicularCrownMeters(
            neighborTierOffsetMeters, neighborDeltaUnits * cellSpacingMeters, chartPointMeters, solidBedElevationMeters,
            terrainGradientXZ, columnAxisTiltXZ, cosineTilt, unusedAxial);
        const float neighborWallMeters = bisectorDistanceMeters + jointHalfWidthMeters;
        const float neighborPrismMeters =
            evaluateChamferedPrismIntersectionMeters(neighborWallMeters, neighborCapMeters, columnEdgeBevelMeters);
        if (neighborPrismMeters < minimumNeighborPrismMeters) {
            minimumNeighborPrismMeters = neighborPrismMeters;
            closestVisualCell = neighborCell;
            closestVisualCapMinusWall = neighborCapMeters - neighborWallMeters;
            prismBest = plane;
        }
    }

    const float winningTierHash =
        hashPrismaticCellUnitFloat(int3(winningCell.x, 37, winningCell.y), planetSeed ^ 0x53544550u);
    const float winningTierOffsetMeters = (floor(winningTierHash * 6.0) * 0.20 - 0.24) * stepSpacingMeters * 1.85;
    float winningAxialDepthMeters = 0.0;
    const float winningCapMeters = evaluateCachedPerpendicularCrownMeters(
        winningTierOffsetMeters, winningDeltaUnits * cellSpacingMeters, chartPointMeters, solidBedElevationMeters,
        terrainGradientXZ, columnAxisTiltXZ, cosineTilt, winningAxialDepthMeters);
    const float winningWallMeters = jointHalfWidthMeters - closestEdgeMeters;
    float winningPrismMeters =
        evaluateChamferedPrismIntersectionMeters(winningWallMeters, winningCapMeters, columnEdgeBevelMeters);

    const float cellCrossPhase =
        hashPrismaticCellUnitFloat(int3(winningCell.x, 53, winningCell.y), planetSeed ^ 0x43524F53u);
    const float crossSpacingMeters = clamp(stepSpacingMeters * 0.82, 0.65, 1.35);
    const float crossCycle = frac(winningAxialDepthMeters / crossSpacingMeters + cellCrossPhase);
    const float distanceToCrossJointMeters = min(crossCycle, 1.0 - crossCycle) * crossSpacingMeters;
    winningPrismMeters +=
        0.011 * (1.0 - smoothstep(0.0, 0.030, distanceToCrossJointMeters)) * smoothstep(0.18, 0.55, slopeGradient);

    float colonnadeMeters = winningPrismMeters;
    int2 visualCell = winningCell;
    float capMinusWall = winningCapMeters - winningWallMeters;
    if (minimumNeighborPrismMeters < winningPrismMeters) {
        colonnadeMeters = minimumNeighborPrismMeters;
        visualCell = closestVisualCell;
        capMinusWall = closestVisualCapMinusWall;
    }

    tetrahedronCacheOut.active = true;
    tetrahedronCacheOut.hasSecondNeighbor = (secondEdgeMeters - closestEdgeMeters) < 0.35;
    tetrahedronCacheOut.hasThirdNeighbor =
        !all(closestVisualCell == wallZeroCell) &&
        (!tetrahedronCacheOut.hasSecondNeighbor || !all(closestVisualCell == wallOneCell));
    tetrahedronCacheOut.cellSpacingMeters = cellSpacingMeters;
    tetrahedronCacheOut.inverseCellSpacingMeters = inverseCellSpacingMeters;
    tetrahedronCacheOut.stepSpacingMeters = stepSpacingMeters;
    tetrahedronCacheOut.jointHalfWidthMeters = jointHalfWidthMeters;
    tetrahedronCacheOut.columnEdgeBevelMeters = columnEdgeBevelMeters;
    tetrahedronCacheOut.centerCoolingCoordinate = coolingCoordinate;
    tetrahedronCacheOut.winningCenterUnits = winningCenterUnits;
    tetrahedronCacheOut.winningTierOffsetMeters = winningTierOffsetMeters;
    tetrahedronCacheOut.winningCrossPhase = cellCrossPhase;
    tetrahedronCacheOut.neighborZero = wallZero;
    tetrahedronCacheOut.neighborOne = wallOne;
    tetrahedronCacheOut.neighborTwo = prismBest;

    return finalizeColumnarCoolingOpticsAndDistance(
        colonnadeMeters, currentSignedDistanceMeters, activeWeight, jointHalfWidthMeters, closestEdgeMeters, visualCell,
        capMinusWall, planetSeed, jointCreviceProximityOut, exposedColumnMaskOut, blockAlbedoModulationOut,
        blockMineralTintBiasOut);
}

float evaluateCachedNeighborPrismMeters(CachedColumnarNeighborPlane plane, float2 coolingCoordinate,
                                        float cellSpacingMeters, float jointHalfWidthMeters,
                                        float columnEdgeBevelMeters, float3 chartPointMeters,
                                        float solidBedElevationMeters, float2 terrainGradientXZ,
                                        float2 columnAxisTiltXZ, float cosineTilt, out float bisectorDistanceOut) {
    bisectorDistanceOut = dot(plane.midpointCenterUnits - coolingCoordinate, plane.edgeNormalUnit) * plane.wallScaleMeters;
    float unusedAxial = 0.0;
    const float capMeters = evaluateCachedPerpendicularCrownMeters(
        plane.neighborTierOffsetMeters, (plane.neighborCenterUnits - coolingCoordinate) * cellSpacingMeters,
        chartPointMeters, solidBedElevationMeters, terrainGradientXZ, columnAxisTiltXZ, cosineTilt, unusedAxial);
    return evaluateChamferedPrismIntersectionMeters(bisectorDistanceOut + jointHalfWidthMeters, capMeters,
                                                    columnEdgeBevelMeters);
}

// Zero-anchor, zero-loop, zero-hash prismatic distance tap from precomputed centerCoolingCoordinate.
float evaluateColumnarCoolingDistanceFromTetrahedronCache(float3 chartPointMeters, float currentSignedDistanceMeters,
                                                          float solidBedElevationMeters, float slopeGradient,
                                                          ColumnarCoolingFanWarpCache fanWarpCache,
                                                          float3 offsetFromCenterMeters, float2 terrainGradientXZ,
                                                          float activeWeight, ColumnarCoolingTetrahedronCache cache) {
    if (!cache.active || activeWeight <= 1.0e-3 || abs(currentSignedDistanceMeters) > 10.5) {
        return currentSignedDistanceMeters;
    }
    const float2 fanDeltaXZ = float2(dot(fanWarpCache.displacementGradientEast, offsetFromCenterMeters),
                                     dot(fanWarpCache.displacementGradientSouth, offsetFromCenterMeters));
    const float2 coolingCoordinate =
        cache.centerCoolingCoordinate + (offsetFromCenterMeters.xz + fanDeltaXZ) * cache.inverseCellSpacingMeters;
    const float2 columnAxisTiltXZ = clamp(
        -float2(fanWarpCache.displacementGradientEast.y, fanWarpCache.displacementGradientSouth.y),
        float2(-0.55, -0.55), float2(0.55, 0.55));
    const float cosineTilt = rsqrt(1.0 + dot(columnAxisTiltXZ, columnAxisTiltXZ));

    float bisectorZero = 1.0e6;
    float minimumNeighborPrismMeters = evaluateCachedNeighborPrismMeters(
        cache.neighborZero, coolingCoordinate, cache.cellSpacingMeters, cache.jointHalfWidthMeters,
        cache.columnEdgeBevelMeters, chartPointMeters, solidBedElevationMeters, terrainGradientXZ, columnAxisTiltXZ,
        cosineTilt, bisectorZero);
    float minimumEdgeMeters = bisectorZero;
    if (cache.hasSecondNeighbor) {
        float bisectorOne = 1.0e6;
        minimumNeighborPrismMeters = min(minimumNeighborPrismMeters, evaluateCachedNeighborPrismMeters(
            cache.neighborOne, coolingCoordinate, cache.cellSpacingMeters, cache.jointHalfWidthMeters,
            cache.columnEdgeBevelMeters, chartPointMeters, solidBedElevationMeters, terrainGradientXZ, columnAxisTiltXZ,
            cosineTilt, bisectorOne));
        minimumEdgeMeters = min(minimumEdgeMeters, bisectorOne);
    }
    if (cache.hasThirdNeighbor) {
        float bisectorTwo = 1.0e6;
        minimumNeighborPrismMeters = min(minimumNeighborPrismMeters, evaluateCachedNeighborPrismMeters(
            cache.neighborTwo, coolingCoordinate, cache.cellSpacingMeters, cache.jointHalfWidthMeters,
            cache.columnEdgeBevelMeters, chartPointMeters, solidBedElevationMeters, terrainGradientXZ, columnAxisTiltXZ,
            cosineTilt, bisectorTwo));
        minimumEdgeMeters = min(minimumEdgeMeters, bisectorTwo);
    }

    float winningAxialDepthMeters = 0.0;
    const float winningCapMeters = evaluateCachedPerpendicularCrownMeters(
        cache.winningTierOffsetMeters, (cache.winningCenterUnits - coolingCoordinate) * cache.cellSpacingMeters,
        chartPointMeters, solidBedElevationMeters, terrainGradientXZ, columnAxisTiltXZ, cosineTilt,
        winningAxialDepthMeters);
    float winningPrismMeters = evaluateChamferedPrismIntersectionMeters(
        cache.jointHalfWidthMeters - minimumEdgeMeters, winningCapMeters, cache.columnEdgeBevelMeters);

    const float crossSpacingMeters = clamp(cache.stepSpacingMeters * 0.82, 0.65, 1.35);
    const float crossCycle = frac(winningAxialDepthMeters / crossSpacingMeters + cache.winningCrossPhase);
    const float distanceToCrossJointMeters = min(crossCycle, 1.0 - crossCycle) * crossSpacingMeters;
    winningPrismMeters +=
        0.011 * (1.0 - smoothstep(0.0, 0.030, distanceToCrossJointMeters)) * smoothstep(0.18, 0.55, slopeGradient);

    const float colonnadeMeters = min(winningPrismMeters, minimumNeighborPrismMeters);
    const float watertightColonnadeMeters = min(colonnadeMeters, currentSignedDistanceMeters + 2.25);
    const float effectiveWeight = activeWeight * (1.0 - smoothstep(5.0, 10.0, abs(currentSignedDistanceMeters)));
    return lerp(currentSignedDistanceMeters, watertightColonnadeMeters, effectiveWeight);
}
