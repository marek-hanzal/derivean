// Cohesive Pass 4b fast columnar sharp-feature cache (591 lines): captures 7-cell staggered-hexagonal Voronoi star
// neighbors with CCW flanking planes, tilted V-notch transverse cross-fractures, recessed interlocking joint floor,
// and zero-hash collapsed-segment descriptors ONCE at the hit point so Pass 1c-A and catalog Pass 3b taps evaluate
// with zero Voronoi search loops, zero hashes, and zero world-anchor operations.
#pragma once

#include "sparse-sdf/VolumeStackPrismaticAndMegablocks.slang"

struct CachedColumnarTransverseCrack {
    bool active;
    float planeConstantMeters;
    float2 cleavageTiltSlope;
    float fractureHalfWidthMeters;
    float fractureDepthMeters;
    float2 upperDrumShiftHorizontal;
    float2 lowerDrumShiftHorizontal;
};

struct CachedColumnarNeighborPlanes {
    bool active;
    float2 neighborCenterUnits;
    float neighborTierOffsetMeters;
    float3 sharedPlane;
    float3 previousFlankPlane;
    float3 nextFlankPlane;
};

struct ColumnarCoolingTetrahedronCache {
    bool active;
    float cellSpacingMeters;
    float inverseCellSpacingMeters;
    float jointHalfWidthMeters;
    float columnEdgeBevelMeters;
    float verticalEdgeBevelMeters;
    float jointRecessDepthMeters;
    float2 centerCoolingCoordinate;
    float2 winningCenterUnits;
    float winningTierOffsetMeters;
    CachedColumnarNeighborPlanes neighborZero;
    CachedColumnarNeighborPlanes neighborOne;
    CachedColumnarNeighborPlanes neighborTwo;
    CachedColumnarTransverseCrack winningCrack;
    CachedColumnarTransverseCrack closestNeighborCrack;
    uint closestNeighborSlotIndex;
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

CachedColumnarTransverseCrack captureCachedColumnarTransverseCrack(int2 cellCoordinate, float2 deltaShearedMeters,
                                                                   float axialDepthBelowCrownMeters,
                                                                   float stepSpacingMeters, float slopeGradient,
                                                                   uint planetSeed, out int drumSegmentIndexOut) {
    CachedColumnarTransverseCrack crack = (CachedColumnarTransverseCrack)0;
    drumSegmentIndexOut = 0;
    if (axialDepthBelowCrownMeters <= 0.05 || slopeGradient <= 0.14) {
        return crack;
    }
    const float spacingVariance =
        hashPrismaticCellUnitFloat(int3(cellCoordinate.x, 47, cellCoordinate.y), planetSeed ^ 0x43524F51u);
    const float intervalMeters = clamp(stepSpacingMeters * lerp(0.56, 1.32, spacingVariance), 0.48, 2.05);
    const float phaseFraction =
        hashPrismaticCellUnitFloat(int3(cellCoordinate.x, 53, cellCoordinate.y), planetSeed ^ 0x43524F53u);
    const int baseIndex = int(floor(axialDepthBelowCrownMeters / intervalMeters + phaseFraction));

    float closestAbsolute = 1.0e6;
    float closestSigned = 0.0;
    int closestIndex = baseIndex;
    float closestPlaneConstant = 0.0;
    float2 closestTilt = float2(0.0, 0.0);
    [unroll]
    for (int bandOffset = -1; bandOffset <= 1; ++bandOffset) {
        const int candidateIndex = baseIndex + bandOffset;
        const float jitterFraction = lerp(
            0.18, 0.82,
            hashPrismaticCellUnitFloat(int3(cellCoordinate.x, candidateIndex * 17 + 7, cellCoordinate.y),
                                       planetSeed ^ 0x46524143u));
        const float2 cleavageTilt = float2(
            hashPrismaticCellUnitFloat(int3(cellCoordinate.x, candidateIndex * 23 + 3, cellCoordinate.y),
                                       planetSeed ^ 0x54494C54u) - 0.5,
            hashPrismaticCellUnitFloat(int3(cellCoordinate.x, candidateIndex * 31 + 5, cellCoordinate.y),
                                       planetSeed ^ 0x54494C55u) - 0.5) * 0.24;
        const float planeBase = (float(candidateIndex) + jitterFraction - phaseFraction) * intervalMeters;
        const float signedDelta = axialDepthBelowCrownMeters - (planeBase + dot(deltaShearedMeters, cleavageTilt));
        const float absoluteDelta = abs(signedDelta);
        if (absoluteDelta < closestAbsolute) {
            closestAbsolute = absoluteDelta;
            closestSigned = signedDelta;
            closestIndex = candidateIndex;
            closestPlaneConstant = planeBase;
            closestTilt = cleavageTilt;
        }
    }

    drumSegmentIndexOut = closestSigned < 0.0 ? closestIndex : (closestIndex + 1);
    const float severityHash = hashPrismaticCellUnitFloat(
        int3(cellCoordinate.x, closestIndex * 41 + 11, cellCoordinate.y), planetSeed ^ 0x4352414Bu);
    const float widthSample = hashPrismaticCellUnitFloat(
        int3(cellCoordinate.x, closestIndex * 43 + 13, cellCoordinate.y), planetSeed ^ 0x57494454u);

    crack.active = true;
    crack.planeConstantMeters = closestPlaneConstant;
    crack.cleavageTiltSlope = closestTilt;
    crack.fractureHalfWidthMeters = lerp(0.013, 0.021, widthSample);
    crack.fractureDepthMeters = severityHash < 0.18 ? 0.004 : lerp(0.014, 0.023, (severityHash - 0.18) / 0.82);
    crack.upperDrumShiftHorizontal = float2(
        hashPrismaticCellUnitFloat(int3(cellCoordinate.x, closestIndex * 53 + 17, cellCoordinate.y),
                                   planetSeed ^ 0x44525531u) - 0.5,
        hashPrismaticCellUnitFloat(int3(cellCoordinate.x, closestIndex * 59 + 19, cellCoordinate.y),
                                   planetSeed ^ 0x44525532u) - 0.5) * 0.013;
    crack.lowerDrumShiftHorizontal = float2(
        hashPrismaticCellUnitFloat(int3(cellCoordinate.x, (closestIndex + 1) * 53 + 17, cellCoordinate.y),
                                   planetSeed ^ 0x44525531u) - 0.5,
        hashPrismaticCellUnitFloat(int3(cellCoordinate.x, (closestIndex + 1) * 59 + 19, cellCoordinate.y),
                                   planetSeed ^ 0x44525532u) - 0.5) * 0.013;
    return crack;
}

float evaluateCachedColumnarTransverseCrackOffsetMeters(CachedColumnarTransverseCrack crack, float2 deltaShearedMeters,
                                                        float axialDepthBelowCrownMeters, float wallMeters,
                                                        float capMeters, float slopeGradient,
                                                        out float fractureMaskOut) {
    fractureMaskOut = 0.0;
    if (!crack.active) {
        return 0.0;
    }
    const float activeMask = smoothstep(0.08, 0.22, axialDepthBelowCrownMeters) *
                             smoothstep(-0.18, -0.02, wallMeters - capMeters) * smoothstep(0.14, 0.42, slopeGradient);
    if (activeMask <= 1.0e-4) {
        return 0.0;
    }
    const float signedPlaneDistance =
        axialDepthBelowCrownMeters - (crack.planeConstantMeters + dot(deltaShearedMeters, crack.cleavageTiltSlope));
    const float sharpVNotch =
        saturate(1.0 - sqrt(signedPlaneDistance * signedPlaneDistance + 2.25e-6) / crack.fractureHalfWidthMeters);
    const float2 outwardUnit = -deltaShearedMeters / max(length(deltaShearedMeters), 0.05);
    const float stepBlend =
        smoothstep(-crack.fractureHalfWidthMeters, crack.fractureHalfWidthMeters, signedPlaneDistance);
    const float lateralStep = lerp(dot(crack.upperDrumShiftHorizontal, outwardUnit),
                                   dot(crack.lowerDrumShiftHorizontal, outwardUnit), stepBlend);
    fractureMaskOut = saturate(sharpVNotch * activeMask);
    return (crack.fractureDepthMeters * sharpVNotch + lateralStep) * activeMask;
}

float evaluateCachedNeighborPlanesPrismMeters(CachedColumnarNeighborPlanes plane, float2 coolingCoordinate,
                                              float cellSpacingMeters, float jointHalfWidthMeters,
                                              float columnEdgeBevelMeters, float verticalEdgeBevelMeters,
                                              float3 chartPointMeters, float solidBedElevationMeters,
                                              float2 terrainGradientXZ, float2 columnAxisTiltXZ, float cosineTilt,
                                              out float bisectorDistanceOut, out float unshrunkenFlankWallOut,
                                              out float wallMetersOut, out float capMetersOut,
                                              out float axialDepthOut) {
    bisectorDistanceOut = dot(coolingCoordinate, plane.sharedPlane.xy) + plane.sharedPlane.z;
    const float previousFlank = dot(coolingCoordinate, plane.previousFlankPlane.xy) + plane.previousFlankPlane.z;
    const float nextFlank = dot(coolingCoordinate, plane.nextFlankPlane.xy) + plane.nextFlankPlane.z;
    unshrunkenFlankWallOut = max(previousFlank, nextFlank);
    capMetersOut = evaluateCachedPerpendicularCrownMeters(
        plane.neighborTierOffsetMeters, (plane.neighborCenterUnits - coolingCoordinate) * cellSpacingMeters,
        chartPointMeters, solidBedElevationMeters, terrainGradientXZ, columnAxisTiltXZ, cosineTilt, axialDepthOut);
    wallMetersOut = evaluateChamferedPrismIntersectionMeters(
        bisectorDistanceOut + jointHalfWidthMeters, unshrunkenFlankWallOut + jointHalfWidthMeters,
        verticalEdgeBevelMeters);
    return evaluateChamferedPrismIntersectionMeters(wallMetersOut, capMetersOut, columnEdgeBevelMeters);
}

float captureColumnarCoolingTetrahedronCacheWithFanOffset(
    SparseSdfGridUniforms grid, float3 chartPointMeters, float currentSignedDistanceMeters,
    GpuColumnContextCell columnContext, GpuGeologicalStackRecipe recipe, ColumnarCoolingFanWarpCache fanWarpCache,
    float3 offsetFromFanOriginMeters, float2 terrainGradientXZ, float activeWeight,
    out ColumnarCoolingTetrahedronCache tetrahedronCacheOut, out float jointCreviceProximityOut,
    out float exposedColumnMaskOut, out float blockAlbedoModulationOut, out float blockMineralTintBiasOut) {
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
    const float2 fanDisplacementXZ =
        fanWarpCache.centerDisplacementXZ +
        float2(dot(fanWarpCache.displacementGradientEast, offsetFromFanOriginMeters),
               dot(fanWarpCache.displacementGradientSouth, offsetFromFanOriginMeters));
    const float2 columnAxisTiltXZ = clamp(
        -float2(fanWarpCache.displacementGradientEast.y, fanWarpCache.displacementGradientSouth.y),
        float2(-0.55, -0.55), float2(0.55, 0.55));
    const float cosineTilt = rsqrt(1.0 + dot(columnAxisTiltXZ, columnAxisTiltXZ));
    const WorldLockedCoolingPlaneFrame coolingFrame = buildWorldLockedCoolingPlaneFrame(grid, cellSpacingMeters);
    const int2 anchorCellOrigin = coolingFrame.anchorCellOrigin;
    const float2 coolingCoordinate =
        projectChartXZToCoolingPlaneUnits(coolingFrame, grid, chartPointMeters.xz + fanDisplacementXZ);

    const float hexagonalRowHeight = 0.8660254;
    const int baseRow = int(floor(coolingCoordinate.y / hexagonalRowHeight));
    const float baseOddShift = (baseRow & 1) != 0 ? 0.5 : 0.0;
    const int baseColumn = int(floor(coolingCoordinate.x - baseOddShift));
    const uint planetSeed =
        uint(grid.anchorWorldWholeMetersAndSeedLow.w) ^ asuint(grid.anchorWorldFractionAndSeedHigh.w);

    // 7-cell counter-clockwise staggered-hexagonal star: caches all 6 base neighbors so ~85% of pixels skip Loop 2
    // re-hashing while directly pairing each neighbor with its (index - 1) and (index + 1) flanking wall planes.
    const int2 baseCell = int2(baseColumn, baseRow);
    const float2 baseCenterUnits = computeHexagonalSeedCenterUnitsWorld(baseCell, anchorCellOrigin, planetSeed);
    int2 winningCell = baseCell;
    float2 winningCenterUnits = baseCenterUnits;
    float2 winningDeltaUnits = baseCenterUnits - coolingCoordinate;
    float winningDistanceSquared = dot(winningDeltaUnits, winningDeltaUnits);
    float2 cachedBaseNeighborCenters[6];
    [loop]
    for (uint starIndex = 0u; starIndex < 6u; ++starIndex) {
        const int2 candidateCell = baseCell + computeCounterClockwiseHexagonalNeighborOffset(baseCell, starIndex);
        const float2 centerUnits = computeHexagonalSeedCenterUnitsWorld(candidateCell, anchorCellOrigin, planetSeed);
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
    const float jointHalfWidthMeters = clamp(cellRadiusMeters * 0.028, 0.011, 0.018);
    const float columnEdgeBevelMeters = clamp(recipe.pass4And5Talus.y * 0.35, 0.006, 0.015);
    const float verticalEdgeBevelMeters = min(columnEdgeBevelMeters * 0.75, 0.010);
    const float jointRecessDepthMeters = clamp(jointHalfWidthMeters * 3.8, 0.048, 0.072);

    int2 neighborCells[6];
    float2 neighborCentersUnits[6];
    [unroll]
    for (uint neighborIndex = 0u; neighborIndex < 6u; ++neighborIndex) {
        neighborCells[neighborIndex] =
            winningCell + computeCounterClockwiseHexagonalNeighborOffset(winningCell, neighborIndex);
        neighborCentersUnits[neighborIndex] =
            winningIsBaseCell
                ? cachedBaseNeighborCenters[neighborIndex]
                : computeHexagonalSeedCenterUnitsWorld(neighborCells[neighborIndex], anchorCellOrigin, planetSeed);
    }

    const int2 winningWorldCell = winningCell + anchorCellOrigin;
    const float winningTierHash =
        hashPrismaticCellUnitFloat(int3(winningWorldCell.x, 37, winningWorldCell.y), planetSeed ^ 0x53544550u);
    const float winningTierOffsetMeters = (floor(winningTierHash * 6.0) * 0.20 - 0.24) * stepSpacingMeters * 1.85;
    float winningAxialDepthMeters = 0.0;
    const float2 winningDeltaMeters = mapCoolingPlaneDeltaToChartXZ(coolingFrame, winningDeltaUnits);
    const float winningCapMeters = evaluateCachedPerpendicularCrownMeters(
        winningTierOffsetMeters, winningDeltaMeters, chartPointMeters, solidBedElevationMeters, terrainGradientXZ,
        columnAxisTiltXZ, cosineTilt, winningAxialDepthMeters);

    float closestEdgeMeters = 1.0e6;
    float secondEdgeMeters = 1.0e6;
    float minimumNeighborPrismMeters = 1.0e6;
    float unshrunkenInsideMeters = -1.0e6;
    float minimumUnshrunkenNeighborMeters = 1.0e6;

    CachedColumnarNeighborPlanes wallZero = (CachedColumnarNeighborPlanes)0;
    CachedColumnarNeighborPlanes wallOne = (CachedColumnarNeighborPlanes)0;
    CachedColumnarNeighborPlanes prismBest = (CachedColumnarNeighborPlanes)0;
    uint wallZeroIndex = 6u;
    uint wallOneIndex = 6u;
    uint prismBestIndex = 6u;
    int2 closestNeighborCell = winningCell;
    float2 closestNeighborDeltaMeters = float2(0.0, 0.0);
    float closestNeighborWallMeters = 1.0e6;
    float closestNeighborCapMeters = 1.0e6;
    float closestNeighborAxialDepthMeters = 0.0;

    [loop]
    for (uint neighborIndex = 0u; neighborIndex < 6u; ++neighborIndex) {
        const float2 neighborCenterUnits = neighborCentersUnits[neighborIndex];
        const float2 edgeAxisUnits = neighborCenterUnits - winningCenterUnits;
        const float2 edgeNormalUnit = edgeAxisUnits / max(length(edgeAxisUnits), 1.0e-5);
        const float wallScaleMeters =
            evaluateColumnarBisectorScaleMeters(edgeNormalUnit, cellSpacingMeters, fanWarpCache);
        const float2 sharedMidpointUnits = 0.5 * (winningCenterUnits + neighborCenterUnits);

        const uint previousIndex = (neighborIndex + 5u) % 6u;
        const uint nextIndex = (neighborIndex + 1u) % 6u;
        const float2 previousAxisUnits = neighborCentersUnits[previousIndex] - neighborCenterUnits;
        const float2 previousNormalUnit = previousAxisUnits / max(length(previousAxisUnits), 1.0e-5);
        const float previousScaleMeters =
            evaluateColumnarBisectorScaleMeters(previousNormalUnit, cellSpacingMeters, fanWarpCache);
        const float2 previousMidpointUnits = 0.5 * (neighborCenterUnits + neighborCentersUnits[previousIndex]);
        const float2 nextAxisUnits = neighborCentersUnits[nextIndex] - neighborCenterUnits;
        const float2 nextNormalUnit = nextAxisUnits / max(length(nextAxisUnits), 1.0e-5);
        const float nextScaleMeters =
            evaluateColumnarBisectorScaleMeters(nextNormalUnit, cellSpacingMeters, fanWarpCache);
        const float2 nextMidpointUnits = 0.5 * (neighborCenterUnits + neighborCentersUnits[nextIndex]);

        const int2 neighborWorldCell = neighborCells[neighborIndex] + anchorCellOrigin;
        const float neighborTierHash =
            hashPrismaticCellUnitFloat(int3(neighborWorldCell.x, 37, neighborWorldCell.y), planetSeed ^ 0x53544550u);

        CachedColumnarNeighborPlanes candidatePlane;
        candidatePlane.active = true;
        candidatePlane.neighborCenterUnits = neighborCenterUnits;
        candidatePlane.neighborTierOffsetMeters =
            (floor(neighborTierHash * 6.0) * 0.20 - 0.24) * stepSpacingMeters * 1.85;
        candidatePlane.sharedPlane =
            float3(-edgeNormalUnit * wallScaleMeters, dot(sharedMidpointUnits, edgeNormalUnit) * wallScaleMeters);
        candidatePlane.previousFlankPlane = float3(previousNormalUnit * previousScaleMeters,
                                                   -dot(previousMidpointUnits, previousNormalUnit) * previousScaleMeters);
        candidatePlane.nextFlankPlane =
            float3(nextNormalUnit * nextScaleMeters, -dot(nextMidpointUnits, nextNormalUnit) * nextScaleMeters);

        float bisectorDistanceMeters = 1.0e6;
        float unshrunkenFlankWallMeters = 1.0e6;
        float neighborWallMeters = 1.0e6;
        float neighborCapMeters = 1.0e6;
        float neighborAxialDepthMeters = 0.0;
        const float neighborPrismMeters = evaluateCachedNeighborPlanesPrismMeters(
            candidatePlane, coolingCoordinate, cellSpacingMeters, jointHalfWidthMeters, columnEdgeBevelMeters,
            verticalEdgeBevelMeters, chartPointMeters, solidBedElevationMeters, terrainGradientXZ, columnAxisTiltXZ,
            cosineTilt, bisectorDistanceMeters, unshrunkenFlankWallMeters, neighborWallMeters, neighborCapMeters,
            neighborAxialDepthMeters);

        if (bisectorDistanceMeters < closestEdgeMeters) {
            secondEdgeMeters = closestEdgeMeters;
            wallOne = wallZero;
            wallOneIndex = wallZeroIndex;
            closestEdgeMeters = bisectorDistanceMeters;
            wallZero = candidatePlane;
            wallZeroIndex = neighborIndex;
        } else if (bisectorDistanceMeters < secondEdgeMeters) {
            secondEdgeMeters = bisectorDistanceMeters;
            wallOne = candidatePlane;
            wallOneIndex = neighborIndex;
        }
        if (neighborPrismMeters < minimumNeighborPrismMeters) {
            minimumNeighborPrismMeters = neighborPrismMeters;
            prismBest = candidatePlane;
            prismBestIndex = neighborIndex;
            closestNeighborCell = neighborCells[neighborIndex];
            closestNeighborDeltaMeters =
                mapCoolingPlaneDeltaToChartXZ(coolingFrame, neighborCenterUnits - coolingCoordinate);
            closestNeighborWallMeters = neighborWallMeters;
            closestNeighborCapMeters = neighborCapMeters;
            closestNeighborAxialDepthMeters = neighborAxialDepthMeters;
        }
        if (winningCapMeters <= 0.0) {
            unshrunkenInsideMeters = max(
                unshrunkenInsideMeters, -length(float2(max(bisectorDistanceMeters, 0.0), max(-neighborCapMeters, 0.0))));
        } else {
            minimumUnshrunkenNeighborMeters = min(
                minimumUnshrunkenNeighborMeters,
                max(max(bisectorDistanceMeters, unshrunkenFlankWallMeters), neighborCapMeters));
        }
    }

    const float winningWallMeters = evaluateChamferedPrismIntersectionMeters(
        jointHalfWidthMeters - closestEdgeMeters, jointHalfWidthMeters - secondEdgeMeters, verticalEdgeBevelMeters);
    float winningPrismMeters =
        evaluateChamferedPrismIntersectionMeters(winningWallMeters, winningCapMeters, columnEdgeBevelMeters);

    int winningDrumSegmentIndex = 0;
    const CachedColumnarTransverseCrack winningCrack = captureCachedColumnarTransverseCrack(
        winningWorldCell, winningDeltaMeters, winningAxialDepthMeters, stepSpacingMeters, slopeGradient, planetSeed,
        winningDrumSegmentIndex);
    float winningCrossFractureMask = 0.0;
    winningPrismMeters += evaluateCachedColumnarTransverseCrackOffsetMeters(
        winningCrack, winningDeltaMeters, winningAxialDepthMeters, winningWallMeters, winningCapMeters, slopeGradient,
        winningCrossFractureMask);

    int neighborDrumSegmentIndex = 0;
    CachedColumnarTransverseCrack neighborCrack = (CachedColumnarTransverseCrack)0;
    float neighborCrossFractureMask = 0.0;
    if (minimumNeighborPrismMeters < winningPrismMeters + 0.12) {
        neighborCrack = captureCachedColumnarTransverseCrack(
            closestNeighborCell + anchorCellOrigin, closestNeighborDeltaMeters, closestNeighborAxialDepthMeters,
            stepSpacingMeters, slopeGradient, planetSeed, neighborDrumSegmentIndex);
        minimumNeighborPrismMeters += evaluateCachedColumnarTransverseCrackOffsetMeters(
            neighborCrack, closestNeighborDeltaMeters, closestNeighborAxialDepthMeters, closestNeighborWallMeters,
            closestNeighborCapMeters, slopeGradient, neighborCrossFractureMask);
    }

    float shrunkenColonnadeMeters = winningPrismMeters;
    int2 visualCell = winningWorldCell;
    int visualDrumSegmentIndex = winningDrumSegmentIndex;
    float visualCapMinusWall = winningCapMeters - winningWallMeters;
    float visualCrossFractureMask = winningCrossFractureMask;
    if (minimumNeighborPrismMeters < winningPrismMeters) {
        shrunkenColonnadeMeters = minimumNeighborPrismMeters;
        visualCell = closestNeighborCell + anchorCellOrigin;
        visualDrumSegmentIndex = neighborDrumSegmentIndex;
        visualCapMinusWall = closestNeighborCapMeters - closestNeighborWallMeters;
        visualCrossFractureMask = neighborCrossFractureMask;
    }

    const float unshrunkenColonnadeMeters = winningCapMeters <= 0.0
                                                ? max(winningCapMeters, unshrunkenInsideMeters)
                                                : min(winningCapMeters, minimumUnshrunkenNeighborMeters);
    const float jointCoreMeters = unshrunkenColonnadeMeters + jointRecessDepthMeters;
    const float colonnadeMeters = min(shrunkenColonnadeMeters, jointCoreMeters);
    const float jointFloorMask = 1.0 - smoothstep(-0.004, 0.012, jointCoreMeters - shrunkenColonnadeMeters);

    tetrahedronCacheOut.active = true;
    tetrahedronCacheOut.cellSpacingMeters = cellSpacingMeters;
    tetrahedronCacheOut.inverseCellSpacingMeters = inverseCellSpacingMeters;
    tetrahedronCacheOut.jointHalfWidthMeters = jointHalfWidthMeters;
    tetrahedronCacheOut.columnEdgeBevelMeters = columnEdgeBevelMeters;
    tetrahedronCacheOut.verticalEdgeBevelMeters = verticalEdgeBevelMeters;
    tetrahedronCacheOut.jointRecessDepthMeters = jointRecessDepthMeters;
    tetrahedronCacheOut.centerCoolingCoordinate = coolingCoordinate;
    tetrahedronCacheOut.winningCenterUnits = winningCenterUnits;
    tetrahedronCacheOut.winningTierOffsetMeters = winningTierOffsetMeters;
    tetrahedronCacheOut.neighborZero = wallZero;
    tetrahedronCacheOut.neighborOne = wallOne;
    tetrahedronCacheOut.neighborOne.active = wallOne.active && (secondEdgeMeters - closestEdgeMeters) < 0.35;
    tetrahedronCacheOut.neighborTwo = prismBest;
    tetrahedronCacheOut.neighborTwo.active = prismBest.active && (prismBestIndex != wallZeroIndex) &&
                                             (!tetrahedronCacheOut.neighborOne.active || prismBestIndex != wallOneIndex);
    tetrahedronCacheOut.winningCrack = winningCrack;
    tetrahedronCacheOut.closestNeighborCrack = neighborCrack;
    tetrahedronCacheOut.closestNeighborSlotIndex =
        prismBestIndex == wallZeroIndex
            ? 0u
            : ((tetrahedronCacheOut.neighborOne.active && prismBestIndex == wallOneIndex) ? 1u : 2u);

    return finalizeColumnarCoolingOpticsAndDistanceWithDetail(
        colonnadeMeters, currentSignedDistanceMeters, activeWeight, jointHalfWidthMeters, closestEdgeMeters, visualCell,
        visualDrumSegmentIndex, visualCapMinusWall, visualCrossFractureMask, jointFloorMask, planetSeed,
        jointCreviceProximityOut, exposedColumnMaskOut, blockAlbedoModulationOut, blockMineralTintBiasOut);
}

float captureColumnarCoolingTetrahedronCache(SparseSdfGridUniforms grid, float3 chartPointMeters,
                                             float currentSignedDistanceMeters, GpuColumnContextCell columnContext,
                                             GpuGeologicalStackRecipe recipe, ColumnarCoolingFanWarpCache fanWarpCache,
                                             float2 terrainGradientXZ, float activeWeight,
                                             out ColumnarCoolingTetrahedronCache tetrahedronCacheOut,
                                             out float jointCreviceProximityOut, out float exposedColumnMaskOut,
                                             out float blockAlbedoModulationOut, out float blockMineralTintBiasOut) {
    return captureColumnarCoolingTetrahedronCacheWithFanOffset(
        grid, chartPointMeters, currentSignedDistanceMeters, columnContext, recipe, fanWarpCache, float3(0.0, 0.0, 0.0),
        terrainGradientXZ, activeWeight, tetrahedronCacheOut, jointCreviceProximityOut, exposedColumnMaskOut,
        blockAlbedoModulationOut, blockMineralTintBiasOut);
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

    float winningAxialDepthMeters = 0.0;
    const float2 winningDeltaMeters = (cache.winningCenterUnits - coolingCoordinate) * cache.cellSpacingMeters;
    const float winningCapMeters = evaluateCachedPerpendicularCrownMeters(
        cache.winningTierOffsetMeters, winningDeltaMeters, chartPointMeters, solidBedElevationMeters, terrainGradientXZ,
        columnAxisTiltXZ, cosineTilt, winningAxialDepthMeters);

    float closestEdgeMeters = 1.0e6;
    float secondEdgeMeters = 1.0e6;
    float minimumNeighborPrismMeters = 1.0e6;
    float unshrunkenInsideMeters = -1.0e6;
    float minimumUnshrunkenNeighborMeters = 1.0e6;

    CachedColumnarNeighborPlanes planes[3] = {cache.neighborZero, cache.neighborOne, cache.neighborTwo};
    [unroll]
    for (uint slotIndex = 0u; slotIndex < 3u; ++slotIndex) {
        if (!planes[slotIndex].active) {
            continue;
        }
        float bisectorDistanceMeters = 1.0e6;
        float unshrunkenFlankWallMeters = 1.0e6;
        float neighborWallMeters = 1.0e6;
        float neighborCapMeters = 1.0e6;
        float neighborAxialDepthMeters = 0.0;
        float neighborPrismMeters = evaluateCachedNeighborPlanesPrismMeters(
            planes[slotIndex], coolingCoordinate, cache.cellSpacingMeters, cache.jointHalfWidthMeters,
            cache.columnEdgeBevelMeters, cache.verticalEdgeBevelMeters, chartPointMeters, solidBedElevationMeters,
            terrainGradientXZ, columnAxisTiltXZ, cosineTilt, bisectorDistanceMeters, unshrunkenFlankWallMeters,
            neighborWallMeters, neighborCapMeters, neighborAxialDepthMeters);
        if (slotIndex == cache.closestNeighborSlotIndex && cache.closestNeighborCrack.active) {
            float unusedMask = 0.0;
            neighborPrismMeters += evaluateCachedColumnarTransverseCrackOffsetMeters(
                cache.closestNeighborCrack,
                (planes[slotIndex].neighborCenterUnits - coolingCoordinate) * cache.cellSpacingMeters,
                neighborAxialDepthMeters, neighborWallMeters, neighborCapMeters, slopeGradient, unusedMask);
        }
        if (bisectorDistanceMeters < closestEdgeMeters) {
            secondEdgeMeters = closestEdgeMeters;
            closestEdgeMeters = bisectorDistanceMeters;
        } else if (bisectorDistanceMeters < secondEdgeMeters) {
            secondEdgeMeters = bisectorDistanceMeters;
        }
        minimumNeighborPrismMeters = min(minimumNeighborPrismMeters, neighborPrismMeters);
        if (winningCapMeters <= 0.0) {
            unshrunkenInsideMeters = max(
                unshrunkenInsideMeters, -length(float2(max(bisectorDistanceMeters, 0.0), max(-neighborCapMeters, 0.0))));
        } else {
            minimumUnshrunkenNeighborMeters = min(
                minimumUnshrunkenNeighborMeters,
                max(max(bisectorDistanceMeters, unshrunkenFlankWallMeters), neighborCapMeters));
        }
    }

    const float winningWallMeters = evaluateChamferedPrismIntersectionMeters(
        cache.jointHalfWidthMeters - closestEdgeMeters, cache.jointHalfWidthMeters - secondEdgeMeters,
        cache.verticalEdgeBevelMeters);
    float winningPrismMeters =
        evaluateChamferedPrismIntersectionMeters(winningWallMeters, winningCapMeters, cache.columnEdgeBevelMeters);
    float unusedWinningMask = 0.0;
    winningPrismMeters += evaluateCachedColumnarTransverseCrackOffsetMeters(
        cache.winningCrack, winningDeltaMeters, winningAxialDepthMeters, winningWallMeters, winningCapMeters,
        slopeGradient, unusedWinningMask);

    const float shrunkenColonnadeMeters = min(winningPrismMeters, minimumNeighborPrismMeters);
    const float unshrunkenColonnadeMeters = winningCapMeters <= 0.0
                                                ? max(winningCapMeters, unshrunkenInsideMeters)
                                                : min(winningCapMeters, minimumUnshrunkenNeighborMeters);
    const float colonnadeMeters = min(shrunkenColonnadeMeters, unshrunkenColonnadeMeters + cache.jointRecessDepthMeters);
    const float watertightColonnadeMeters = min(colonnadeMeters, currentSignedDistanceMeters + 2.25);
    const float effectiveWeight = activeWeight * (1.0 - smoothstep(5.0, 10.0, abs(currentSignedDistanceMeters)));
    return lerp(currentSignedDistanceMeters, watertightColonnadeMeters, effectiveWeight);
}
