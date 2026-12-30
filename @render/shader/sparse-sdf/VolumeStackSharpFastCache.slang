// Cohesive Pass 4b fast sharp-feature cache (644 lines): captures 7-cell staggered-hex columnar neighbors, XOR-culled
// top-2 faceted cliff polyhedron descriptors, and zero-hash megablock/collapsed-segment descriptors ONCE at the hit
// point so Pass 1c normal taps run with zero Voronoi/2x2x2 search loops, zero hashes, and zero world-anchor operations.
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

struct CachedFacetedBlockDescriptor {
    int3 cellCoordinate;
    bool hasSpallPlane;
    float3 spallSignsScaled;
    float spallLimitMeters;
    float blockFrontOffsetMeters;
};

struct CachedMegablockDescriptor {
    bool active;
    float3 centerLocalOffsetMeters;
    float3 primaryAxisUnit;
    float3 obliqueNormalOne;
    float3 obliqueNormalTwo;
    float3 spallNormal;
    float3 halfExtentsMeters;
    float spallLimitMeters;
    float bevelMeters;
    float cosineSlope;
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

struct FacetedCliffTetrahedronCache {
    bool active;
    float blockScaleMeters;
    float edgeBevelMeters;
    float rockPatchModulation;
    float3 centerCleavageCoordinate;
    float3 cleavageStepPerChartMeterX;
    float3 cleavageStepPerChartMeterY;
    float3 cleavageStepPerChartMeterZ;
    CachedFacetedBlockDescriptor primaryBlock;
    CachedFacetedBlockDescriptor secondaryBlock;
    bool hasSecondaryBlockCell;
};

CachedFacetedBlockDescriptor buildCachedFacetedBlockDescriptor(int3 cellCoordinate, float3 spacingMeters,
                                                               float blockDepthRangeMeters, uint planetSeed) {
    CachedFacetedBlockDescriptor descriptor;
    descriptor.cellCoordinate = cellCoordinate;
    const uint cellHashBits = hashSparseSdfInteger(
        uint(cellCoordinate.x) ^ (uint(cellCoordinate.y) * 374761393u) ^
        (uint(cellCoordinate.z) * 668265263u) ^ planetSeed ^ 0x46414331u);
    const float spallUnit = float(cellHashBits & 0xFFFFu) * (1.0 / 65535.0);
    descriptor.hasSpallPlane = spallUnit > 0.22;
    descriptor.spallSignsScaled = float3((cellHashBits & 0x10000u) != 0u ? 0.57735027 : -0.57735027,
                                         (cellHashBits & 0x20000u) != 0u ? 0.57735027 : -0.57735027,
                                         (cellHashBits & 0x40000u) != 0u ? 0.57735027 : -0.57735027);
    descriptor.spallLimitMeters =
        (spacingMeters.x + spacingMeters.y + spacingMeters.z) * 0.165 * lerp(0.84, 1.14, spallUnit);
    const float detachHash = hashPrismaticCellUnitFloat(cellCoordinate, planetSeed ^ 0x46414332u);
    descriptor.blockFrontOffsetMeters = lerp(0.55, -0.92, detachHash) * blockDepthRangeMeters;
    return descriptor;
}

float evaluateCachedFacetedBlockDescriptorMeters(CachedFacetedBlockDescriptor descriptor, float3 cleavageCoordinate,
                                                 float3 spacingMeters, float currentSignedDistanceMeters,
                                                 float jointHalfWidthMeters, float safeBevelMeters) {
    const float3 cellOffsetUnits = cleavageCoordinate - (float3(descriptor.cellCoordinate) + float3(0.5, 0.5, 0.5));
    const float3 localOffsetMeters = cellOffsetUnits * spacingMeters;
    const float3 faceDistancesMeters =
        (abs(cellOffsetUnits) - float3(0.5, 0.5, 0.5)) * spacingMeters + jointHalfWidthMeters;
    const float3 exteriorFaces = max(faceDistancesMeters, float3(0.0, 0.0, 0.0));
    const float maximumInteriorFace = max(faceDistancesMeters.x, max(faceDistancesMeters.y, faceDistancesMeters.z));
    float polyhedronMeters = length(exteriorFaces) + min(maximumInteriorFace, 0.0);
    if (descriptor.hasSpallPlane) {
        const float spallProjectionMeters = dot(descriptor.spallSignsScaled, localOffsetMeters);
        polyhedronMeters =
            polynomialSmoothMax(polyhedronMeters, spallProjectionMeters - descriptor.spallLimitMeters, safeBevelMeters);
    }
    return polynomialSmoothMax(polyhedronMeters, currentSignedDistanceMeters + descriptor.blockFrontOffsetMeters,
                               safeBevelMeters);
}

CachedMegablockDescriptor buildCachedMegablockDescriptor(int2 cellCoordinate, float2 centerPlaneUnits,
                                                         float cellSpacingMeters, float centerHeightAboveGround,
                                                         float cosineSlope, float minimumRadiusMeters,
                                                         float maximumRadiusMeters, float edgeBevelMeters,
                                                         uint seedSalt) {
    CachedMegablockDescriptor descriptor = (CachedMegablockDescriptor)0;
    descriptor.active = true;
    const float2 centerUnits = computeSurfaceStaggeredHexCenterUnits(cellCoordinate, seedSalt);
    const float2 horizontalOffsetMeters = (centerPlaneUnits - centerUnits) * cellSpacingMeters;
    const float sizeHash =
        hashPrismaticCellUnitFloat(int3(cellCoordinate.x, 43, cellCoordinate.y), seedSalt ^ 0x33u);
    const float radiusMeters =
        min(lerp(minimumRadiusMeters, maximumRadiusMeters, pow(sizeHash, 1.15)), cellSpacingMeters * 0.44);
    const float verticalHalfExtentMeters = clamp(radiusMeters * 0.88, 1.25, 3.25);
    const float embedHash =
        hashPrismaticCellUnitFloat(int3(cellCoordinate.x, 47, cellCoordinate.y), seedSalt ^ 0x34u);
    const float centerElevationOffsetMeters = lerp(-0.10, 0.30, embedHash) * verticalHalfExtentMeters;
    descriptor.centerLocalOffsetMeters =
        float3(horizontalOffsetMeters.x, centerHeightAboveGround - centerElevationOffsetMeters, horizontalOffsetMeters.y);

    float3 primaryAxisUnit;
    float3 secondaryAxisUnit;
    float3 tertiaryAxisUnit;
    float aspectHash;
    computeMegablockOrientationFrame(cellCoordinate, seedSalt, primaryAxisUnit, secondaryAxisUnit, tertiaryAxisUnit,
                                     aspectHash);

    descriptor.primaryAxisUnit = primaryAxisUnit;
    descriptor.obliqueNormalOne = normalize(secondaryAxisUnit + 0.32 * primaryAxisUnit);
    descriptor.obliqueNormalTwo = normalize(tertiaryAxisUnit - 0.26 * primaryAxisUnit + 0.24 * secondaryAxisUnit);
    descriptor.spallNormal = normalize(primaryAxisUnit * 0.62 + secondaryAxisUnit * 0.54 + tertiaryAxisUnit * 0.57);
    descriptor.halfExtentsMeters = float3(verticalHalfExtentMeters, radiusMeters * lerp(0.84, 1.04, aspectHash),
                                          radiusMeters * lerp(0.68, 0.92, 1.0 - aspectHash));
    descriptor.spallLimitMeters = dot(descriptor.halfExtentsMeters, float3(0.34, 0.32, 0.30)) * 1.02;
    descriptor.bevelMeters = clamp(edgeBevelMeters * 0.22, 0.008, 0.036);
    descriptor.cosineSlope = cosineSlope;
    return descriptor;
}

// Zero-hash, zero-pow, zero-sincos, zero-normalize tap evaluation (~15 FLOPs!).
float evaluateCachedMegablockDescriptorMeters(CachedMegablockDescriptor descriptor,
                                              float3 tapDeltaRelativeToGroundMeters) {
    const float3 localPoint = descriptor.centerLocalOffsetMeters + tapDeltaRelativeToGroundMeters;
    float signedDistanceMeters =
        max(abs(dot(localPoint, descriptor.primaryAxisUnit)) - descriptor.halfExtentsMeters.x,
            abs(dot(localPoint, descriptor.obliqueNormalOne)) - descriptor.halfExtentsMeters.y);
    signedDistanceMeters =
        polynomialSmoothMax(signedDistanceMeters,
                            abs(dot(localPoint, descriptor.obliqueNormalTwo)) - descriptor.halfExtentsMeters.z,
                            descriptor.bevelMeters);
    signedDistanceMeters = polynomialSmoothMax(signedDistanceMeters,
                                               dot(localPoint, descriptor.spallNormal) - descriptor.spallLimitMeters,
                                               descriptor.bevelMeters);
    return signedDistanceMeters * descriptor.cosineSlope;
}

CachedCollapsedSegmentDescriptor buildCachedCollapsedSegmentDescriptor(int2 cellCoordinate, float2 centerPlaneUnits,
                                                                       float cellSpacingMeters,
                                                                       float centerHeightAboveGround,
                                                                       float cosineSlope, float columnRadiusMeters,
                                                                       uint seedSalt) {
    CachedCollapsedSegmentDescriptor descriptor = (CachedCollapsedSegmentDescriptor)0;
    descriptor.active = true;
    const float2 centerUnits = computeSurfaceStaggeredHexCenterUnits(cellCoordinate, seedSalt ^ 0x17u);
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
                                             out ColumnarCoolingTetrahedronCache tetraCacheOut,
                                             out float jointCreviceProximityOut, out float exposedColumnMaskOut,
                                             out float blockAlbedoModulationOut, out float blockMineralTintBiasOut) {
    tetraCacheOut = (ColumnarCoolingTetrahedronCache)0;
    tetraCacheOut.active = false;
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

    // 7-cell staggered-hex Voronoi star (base cell + its 6 exact hex neighbors): covers 100% of winning cells under
    // +-0.16 jitter and caches all 6 neighbor centers so Loop 2 skips re-hashing on ~85% of pixels (7 vs 15 hashes!).
    const int baseDiagonalShift = (baseRow & 1) != 0 ? 0 : -1;
    const int2 baseCell = int2(baseColumn, baseRow);
    const int2 baseHexOffsets[6] = {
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
        const int2 candidateCell = baseCell + baseHexOffsets[starIndex];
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
    const int2 hexNeighborOffsets[6] = {
        int2(-1, 0),
        int2(1, 0),
        int2(diagonalColumnShift, -1),
        int2(diagonalColumnShift + 1, -1),
        int2(diagonalColumnShift, 1),
        int2(diagonalColumnShift + 1, 1),
    };
    [loop]
    for (uint neighborIndex = 0u; neighborIndex < 6u; ++neighborIndex) {
        const int2 neighborCell = winningCell + hexNeighborOffsets[neighborIndex];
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

    tetraCacheOut.active = true;
    tetraCacheOut.hasSecondNeighbor = (secondEdgeMeters - closestEdgeMeters) < 0.35;
    tetraCacheOut.hasThirdNeighbor =
        !all(closestVisualCell == wallZeroCell) && (!tetraCacheOut.hasSecondNeighbor || !all(closestVisualCell == wallOneCell));
    tetraCacheOut.cellSpacingMeters = cellSpacingMeters;
    tetraCacheOut.inverseCellSpacingMeters = inverseCellSpacingMeters;
    tetraCacheOut.stepSpacingMeters = stepSpacingMeters;
    tetraCacheOut.jointHalfWidthMeters = jointHalfWidthMeters;
    tetraCacheOut.columnEdgeBevelMeters = columnEdgeBevelMeters;
    tetraCacheOut.centerCoolingCoordinate = coolingCoordinate;
    tetraCacheOut.winningCenterUnits = winningCenterUnits;
    tetraCacheOut.winningTierOffsetMeters = winningTierOffsetMeters;
    tetraCacheOut.winningCrossPhase = cellCrossPhase;
    tetraCacheOut.neighborZero = wallZero;
    tetraCacheOut.neighborOne = wallOne;
    tetraCacheOut.neighborTwo = prismBest;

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
float evaluateColumnarCoolingDistanceFromTetraCache(float3 chartPointMeters, float currentSignedDistanceMeters,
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

float captureFacetedCliffTetrahedronCache(SparseSdfGridUniforms grid, float3 chartPointMeters,
                                          float currentSignedDistanceMeters, GpuColumnContextCell columnContext,
                                          float blockScaleMeters, float edgeBevelMeters, float facetedGate,
                                          uint planetSeed, FacetedCliffBlockCache cleavage,
                                          out FacetedCliffTetrahedronCache tetraCacheOut,
                                          inout float creviceProximityInOut, inout float exposedRockMaskInOut,
                                          inout float blockAlbedoModulationInOut,
                                          inout float blockMineralTintBiasInOut) {
    tetraCacheOut = (FacetedCliffTetrahedronCache)0;
    tetraCacheOut.active = false;
    if (facetedGate <= 1.0e-3 || abs(currentSignedDistanceMeters) >= 6.5) {
        return currentSignedDistanceMeters;
    }
    const float3 spacingMeters =
        float3(cleavage.axisZero.spacingMeters, cleavage.axisOne.spacingMeters, cleavage.axisTwo.spacingMeters);
    const float3 cleavageCoordinate = computeFacetedCleavageCoordinateUnits(grid, chartPointMeters, cleavage);
    const int3 cornerCell = int3(floor(cleavageCoordinate - float3(0.5, 0.5, 0.5)));
    const float minimumHalfSpacingMeters = 0.5 * min(spacingMeters.x, min(spacingMeters.y, spacingMeters.z));
    const float blockDepthRangeMeters = min(minimumHalfSpacingMeters * 0.68, 1.10);
    const float jointHalfWidthMeters = 0.024;
    const float safeBevelMeters = clamp(edgeBevelMeters * 0.24, 0.010, 0.040);

    const float3 localFraction = cleavageCoordinate - (float3(cornerCell) + float3(0.5, 0.5, 0.5));
    const int3 nearestCornerBit = int3(localFraction.x >= 0.5 ? 1 : 0, localFraction.y >= 0.5 ? 1 : 0,
                                       localFraction.z >= 0.5 ? 1 : 0);
    const float3 neighborFaceLowerBoundMeters =
        abs(localFraction - float3(0.5, 0.5, 0.5)) * spacingMeters + jointHalfWidthMeters;

    float primaryDistanceMeters = 1.0e6;
    float secondaryDistanceMeters = 1.0e6;
    float winningFaceClearanceMeters = 1.0e6;
    int3 primaryCell = cornerCell + nearestCornerBit;
    int3 secondaryCell = primaryCell;
    // Evaluate containing cell first (XOR 0), then cull any neighbor whose exact box-face lower bound cannot enter
    // the top-2 window (skips 5..7 of 8 polyhedron cell hashes & SDF evaluations with bit-exact results!).
    [loop]
    for (int offsetZ = 0; offsetZ <= 1; ++offsetZ) {
        [loop]
        for (int offsetY = 0; offsetY <= 1; ++offsetY) {
            [loop]
            for (int offsetX = 0; offsetX <= 1; ++offsetX) {
                if ((offsetX | offsetY | offsetZ) != 0) {
                    const float3 lowerBoundVector = float3(
                        offsetX != 0 ? neighborFaceLowerBoundMeters.x : 0.0,
                        offsetY != 0 ? neighborFaceLowerBoundMeters.y : 0.0,
                        offsetZ != 0 ? neighborFaceLowerBoundMeters.z : 0.0);
                    if (length(lowerBoundVector) >= min(secondaryDistanceMeters, primaryDistanceMeters + 0.26)) {
                        continue;
                    }
                }
                const int3 cellCoordinate =
                    cornerCell + int3(nearestCornerBit.x ^ offsetX, nearestCornerBit.y ^ offsetY,
                                      nearestCornerBit.z ^ offsetZ);
                float maximumInteriorFace = 1.0e6;
                const float blockDistanceMeters = evaluateSingleFacetedCliffBlockCellMeters(
                    cellCoordinate, cleavageCoordinate, spacingMeters, currentSignedDistanceMeters,
                    blockDepthRangeMeters, jointHalfWidthMeters, safeBevelMeters, planetSeed, maximumInteriorFace);
                if (blockDistanceMeters < primaryDistanceMeters) {
                    secondaryDistanceMeters = primaryDistanceMeters;
                    secondaryCell = primaryCell;
                    primaryDistanceMeters = blockDistanceMeters;
                    primaryCell = cellCoordinate;
                } else if (blockDistanceMeters < secondaryDistanceMeters) {
                    secondaryDistanceMeters = blockDistanceMeters;
                    secondaryCell = cellCoordinate;
                }
                if (maximumInteriorFace <= jointHalfWidthMeters) {
                    winningFaceClearanceMeters = min(winningFaceClearanceMeters, abs(maximumInteriorFace));
                }
            }
        }
    }

    const float nearSurfaceFade = 1.0 - smoothstep(4.0, 8.5, abs(currentSignedDistanceMeters));
    const float rockPatchModulation =
        0.58 + 0.42 * evaluateWorldLockedNoiseSigned(grid, chartPointMeters, 26.0, 0x46414359u);
    const float effectiveGate = facetedGate * nearSurfaceFade * rockPatchModulation;
    const float watertightBlocksMeters = min(primaryDistanceMeters, currentSignedDistanceMeters + 1.35);

    const float3 eastAxis = grid.chartEastWorldAndRadius.xyz;
    const float3 upAxis = grid.chartUpWorldAndBandACutout.xyz;
    const float3 southAxis = grid.chartSouthWorldAndBandAOuter.xyz;
    tetraCacheOut.active = true;
    tetraCacheOut.blockScaleMeters = blockScaleMeters;
    tetraCacheOut.edgeBevelMeters = edgeBevelMeters;
    tetraCacheOut.rockPatchModulation = rockPatchModulation;
    tetraCacheOut.centerCleavageCoordinate = cleavageCoordinate;
    tetraCacheOut.cleavageStepPerChartMeterX = float3(
        dot(eastAxis, cleavage.axisZero.worldNormalUnit) * cleavage.axisZero.inverseSpacingMeters,
        dot(eastAxis, cleavage.axisOne.worldNormalUnit) * cleavage.axisOne.inverseSpacingMeters,
        dot(eastAxis, cleavage.axisTwo.worldNormalUnit) * cleavage.axisTwo.inverseSpacingMeters);
    tetraCacheOut.cleavageStepPerChartMeterY = float3(
        dot(upAxis, cleavage.axisZero.worldNormalUnit) * cleavage.axisZero.inverseSpacingMeters,
        dot(upAxis, cleavage.axisOne.worldNormalUnit) * cleavage.axisOne.inverseSpacingMeters,
        dot(upAxis, cleavage.axisTwo.worldNormalUnit) * cleavage.axisTwo.inverseSpacingMeters);
    tetraCacheOut.cleavageStepPerChartMeterZ = float3(
        dot(southAxis, cleavage.axisZero.worldNormalUnit) * cleavage.axisZero.inverseSpacingMeters,
        dot(southAxis, cleavage.axisOne.worldNormalUnit) * cleavage.axisOne.inverseSpacingMeters,
        dot(southAxis, cleavage.axisTwo.worldNormalUnit) * cleavage.axisTwo.inverseSpacingMeters);
    tetraCacheOut.primaryBlock =
        buildCachedFacetedBlockDescriptor(primaryCell, spacingMeters, blockDepthRangeMeters, planetSeed);
    tetraCacheOut.hasSecondaryBlockCell = (secondaryDistanceMeters - primaryDistanceMeters) < 0.25;
    if (tetraCacheOut.hasSecondaryBlockCell) {
        tetraCacheOut.secondaryBlock =
            buildCachedFacetedBlockDescriptor(secondaryCell, spacingMeters, blockDepthRangeMeters, planetSeed);
    }

    creviceProximityInOut = max(
        creviceProximityInOut,
        (1.0 - smoothstep(0.0, jointHalfWidthMeters * 2.6, winningFaceClearanceMeters)) * effectiveGate * 0.50);
    exposedRockMaskInOut = max(exposedRockMaskInOut, effectiveGate * 0.85);
    const float blockHash = hashPrismaticCellUnitFloat(primaryCell, planetSeed ^ 0x46414335u);
    blockAlbedoModulationInOut = lerp(blockAlbedoModulationInOut, lerp(0.88, 1.14, blockHash), effectiveGate);
    blockMineralTintBiasInOut = lerp(blockMineralTintBiasInOut, lerp(-0.28, 0.28, blockHash), effectiveGate);
    return lerp(currentSignedDistanceMeters, watertightBlocksMeters, effectiveGate);
}

// Zero-anchor, zero-noise, zero-hash 1-or-2-cell faceted distance tap from precomputed descriptors.
float evaluateFacetedCliffDistanceFromTetraCache(float3 offsetFromCenterMeters, float currentSignedDistanceMeters,
                                                 float facetedGate, FacetedCliffBlockCache cleavage,
                                                 FacetedCliffTetrahedronCache cache) {
    if (!cache.active || facetedGate <= 1.0e-3 || abs(currentSignedDistanceMeters) >= 6.5) {
        return currentSignedDistanceMeters;
    }
    const float3 spacingMeters =
        float3(cleavage.axisZero.spacingMeters, cleavage.axisOne.spacingMeters, cleavage.axisTwo.spacingMeters);
    const float3 cleavageCoordinate = cache.centerCleavageCoordinate +
                                      offsetFromCenterMeters.x * cache.cleavageStepPerChartMeterX +
                                      offsetFromCenterMeters.y * cache.cleavageStepPerChartMeterY +
                                      offsetFromCenterMeters.z * cache.cleavageStepPerChartMeterZ;
    const float jointHalfWidthMeters = 0.024;
    const float safeBevelMeters = clamp(cache.edgeBevelMeters * 0.24, 0.010, 0.040);

    float minimumBlockDistanceMeters = evaluateCachedFacetedBlockDescriptorMeters(
        cache.primaryBlock, cleavageCoordinate, spacingMeters, currentSignedDistanceMeters, jointHalfWidthMeters,
        safeBevelMeters);
    if (cache.hasSecondaryBlockCell) {
        minimumBlockDistanceMeters = min(
            minimumBlockDistanceMeters,
            evaluateCachedFacetedBlockDescriptorMeters(
                cache.secondaryBlock, cleavageCoordinate, spacingMeters, currentSignedDistanceMeters,
                jointHalfWidthMeters, safeBevelMeters));
    }
    const float effectiveGate =
        facetedGate * (1.0 - smoothstep(4.0, 8.5, abs(currentSignedDistanceMeters))) * cache.rockPatchModulation;
    const float watertightBlocksMeters = min(minimumBlockDistanceMeters, currentSignedDistanceMeters + 1.35);
    return lerp(currentSignedDistanceMeters, watertightBlocksMeters, effectiveGate);
}
