// Cohesive Pass 3b local-star helper (257 lines): zero-Voronoi-loop, zero-hash local prismatic star schemas and tap
// evaluator shared by Pass 3b columnar resolve for Polish Newton steps and 3-tap forward-difference analytical normals.
#pragma once

#include "sparse-sdf/VolumeStackPrismaticColumns.slang"
#include "CatalogTurntableGeologicalSchema.slang"

struct CachedColumnarTransverseCrack {
    bool active;
    float planeConstantMeters;
    float2 cleavageTiltSlope;
    float fractureHalfWidthMeters;
    float fractureDepthMeters;
    float2 upperDrumShiftHorizontal;
    float2 lowerDrumShiftHorizontal;
    float slopeActivationMask;
};

struct CachedColumnarNeighborPlanes {
    bool active;
    float2 neighborCenterUnits;
    float neighborTierOffsetMeters;
    float2 sharedMidpointUnits;
    float2 sharedNormalUnit;
    float sharedWallScaleMeters;
    float2 previousFlankMidpointUnits;
    float2 previousFlankNormalUnit;
    float previousFlankScaleMeters;
    float2 nextFlankMidpointUnits;
    float2 nextFlankNormalUnit;
    float nextFlankScaleMeters;
};

struct CachedColumnarLocalStar {
    float cellSpacingMeters;
    float inverseCellSpacingMeters;
    float jointHalfWidthMeters;
    float columnEdgeBevelMeters;
    float verticalEdgeBevelMeters;
    float jointRecessDepthMeters;
    float2 centerCoolingCoordinate;
    float2 winningCenterUnits;
    float winningTierOffsetMeters;
    float2 columnAxisTiltHorizontal;
    float cosineTilt;
    CachedColumnarNeighborPlanes neighborZero;
    CachedColumnarNeighborPlanes neighborOne;
    CachedColumnarNeighborPlanes neighborTwo;
    CachedColumnarTransverseCrack winningCrack;
    CachedColumnarTransverseCrack closestNeighborCrack;
    uint closestNeighborSlotIndex;
};

CachedColumnarTransverseCrack captureCachedTransverseCrack(int2 cellCoordinate, float2 deltaShearedMeters,
                                                           float axialDepthBelowCrownMeters, float stepSpacingMeters,
                                                           float slopeGradient, uint planetSeed,
                                                           out int drumSegmentIndexOut) {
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
    for (int offset = -1; offset <= 1; ++offset) {
        const int index = baseIndex + offset;
        const float jitter = lerp(
            0.18, 0.82,
            hashPrismaticCellUnitFloat(int3(cellCoordinate.x, index * 17 + 7, cellCoordinate.y),
                                       planetSeed ^ 0x46524143u));
        const float2 tilt = float2(
            hashPrismaticCellUnitFloat(int3(cellCoordinate.x, index * 23 + 3, cellCoordinate.y),
                                       planetSeed ^ 0x54494C54u) - 0.5,
            hashPrismaticCellUnitFloat(int3(cellCoordinate.x, index * 31 + 5, cellCoordinate.y),
                                       planetSeed ^ 0x54494C55u) - 0.5) * 0.24;
        const float planeBase = (float(index) + jitter - phaseFraction) * intervalMeters;
        const float signedDelta = axialDepthBelowCrownMeters - (planeBase + dot(deltaShearedMeters, tilt));
        const float absDelta = abs(signedDelta);
        if (absDelta < closestAbsolute) {
            closestAbsolute = absDelta;
            closestSigned = signedDelta;
            closestIndex = index;
            closestPlaneConstant = planeBase;
            closestTilt = tilt;
        }
    }

    drumSegmentIndexOut = closestSigned < 0.0 ? closestIndex : (closestIndex + 1);
    const float severity = hashPrismaticCellUnitFloat(
        int3(cellCoordinate.x, closestIndex * 41 + 11, cellCoordinate.y), planetSeed ^ 0x4352414Bu);
    const float widthSample = hashPrismaticCellUnitFloat(
        int3(cellCoordinate.x, closestIndex * 43 + 13, cellCoordinate.y), planetSeed ^ 0x57494454u);

    crack.active = true;
    crack.planeConstantMeters = closestPlaneConstant;
    crack.cleavageTiltSlope = closestTilt;
    crack.fractureHalfWidthMeters = lerp(0.013, 0.021, widthSample);
    crack.fractureDepthMeters = severity < 0.18 ? 0.004 : lerp(0.014, 0.023, (severity - 0.18) / 0.82);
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
    crack.slopeActivationMask = smoothstep(0.14, 0.42, slopeGradient);
    return crack;
}

float evaluateCachedTransverseCrackOffsetMeters(CachedColumnarTransverseCrack crack, float2 deltaShearedMeters,
                                                float axialDepthBelowCrownMeters, float wallMeters, float capMeters,
                                                out float fractureMaskOut) {
    fractureMaskOut = 0.0;
    if (!crack.active) {
        return 0.0;
    }
    const float activeMask = smoothstep(0.08, 0.22, axialDepthBelowCrownMeters) *
                             smoothstep(-0.18, -0.02, wallMeters - capMeters) * crack.slopeActivationMask;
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
                                              float2 terrainGradientHorizontal, float2 columnAxisTiltHorizontal,
                                              float cosineTilt, out float bisectorDistanceOut,
                                              out float unshrunkenFlankWallOut, out float wallMetersOut,
                                              out float capMetersOut, out float axialDepthOut) {
    bisectorDistanceOut =
        dot(plane.sharedMidpointUnits - coolingCoordinate, plane.sharedNormalUnit) * plane.sharedWallScaleMeters;
    const float previousFlank =
        dot(coolingCoordinate - plane.previousFlankMidpointUnits, plane.previousFlankNormalUnit) *
        plane.previousFlankScaleMeters;
    const float nextFlank =
        dot(coolingCoordinate - plane.nextFlankMidpointUnits, plane.nextFlankNormalUnit) * plane.nextFlankScaleMeters;
    unshrunkenFlankWallOut = max(previousFlank, nextFlank);
    capMetersOut = evaluateCachedPerpendicularCrownMeters(
        plane.neighborTierOffsetMeters, (plane.neighborCenterUnits - coolingCoordinate) * cellSpacingMeters,
        chartPointMeters, solidBedElevationMeters, terrainGradientHorizontal, columnAxisTiltHorizontal, cosineTilt,
        axialDepthOut);
    wallMetersOut = evaluateChamferedPrismIntersectionMeters(
        bisectorDistanceOut + jointHalfWidthMeters, unshrunkenFlankWallOut + jointHalfWidthMeters,
        verticalEdgeBevelMeters);
    return evaluateChamferedPrismIntersectionMeters(wallMetersOut, capMetersOut, columnEdgeBevelMeters);
}

// Zero-Voronoi-loop, zero-hash analytical tap evaluation for polish steps and 3-tap forward-difference normals.
float evaluatePrismaticColumnTapFromLocalStar(CatalogTurntableFrameUniforms frameUniforms,
                                              ColumnarCoolingFanWarpCache fanWarpCache, CachedColumnarLocalStar star,
                                              float3 centerHitPointMeters, float3 offsetMeters,
                                              float centerElevationMeters, float2 centerGradientHorizontal,
                                              float slopeGradient) {
    const float3 tapPoint = centerHitPointMeters + offsetMeters;
    const float localElevation = centerElevationMeters + dot(centerGradientHorizontal, offsetMeters.xz);
    const float baseSignedDistance = (tapPoint.y - localElevation) * rsqrt(1.0 + slopeGradient * slopeGradient);
    const float2 fanDeltaHorizontal = float2(dot(fanWarpCache.displacementGradientEast, offsetMeters),
                                             dot(fanWarpCache.displacementGradientSouth, offsetMeters));
    const float2 coolingCoordinate =
        star.centerCoolingCoordinate + (offsetMeters.xz + fanDeltaHorizontal) * star.inverseCellSpacingMeters;

    float winningAxialDepth = 0.0;
    const float2 winningDeltaMeters = (star.winningCenterUnits - coolingCoordinate) * star.cellSpacingMeters;
    const float winningCap = evaluateCachedPerpendicularCrownMeters(
        star.winningTierOffsetMeters, winningDeltaMeters, tapPoint, localElevation, centerGradientHorizontal,
        star.columnAxisTiltHorizontal, star.cosineTilt, winningAxialDepth);

    float closestEdge = 1.0e6;
    float secondEdge = 1.0e6;
    float minimumNeighborPrism = 1.0e6;
    float unshrunkenInside = -1.0e6;
    float minimumUnshrunkenNeighbor = 1.0e6;

    CachedColumnarNeighborPlanes planes[3] = {star.neighborZero, star.neighborOne, star.neighborTwo};
    [unroll]
    for (uint slotIndex = 0u; slotIndex < 3u; ++slotIndex) {
        if (!planes[slotIndex].active) {
            continue;
        }
        float bisectorDistance = 1.0e6;
        float unshrunkenFlank = 1.0e6;
        float wallMeters = 1.0e6;
        float capMeters = 1.0e6;
        float axialDepth = 0.0;
        float prismDistance = evaluateCachedNeighborPlanesPrismMeters(
            planes[slotIndex], coolingCoordinate, star.cellSpacingMeters, star.jointHalfWidthMeters,
            star.columnEdgeBevelMeters, star.verticalEdgeBevelMeters, tapPoint, localElevation, centerGradientHorizontal,
            star.columnAxisTiltHorizontal, star.cosineTilt, bisectorDistance, unshrunkenFlank, wallMeters, capMeters,
            axialDepth);
        if (slotIndex == star.closestNeighborSlotIndex && star.closestNeighborCrack.active) {
            float unusedMask = 0.0;
            prismDistance += evaluateCachedTransverseCrackOffsetMeters(
                star.closestNeighborCrack,
                (planes[slotIndex].neighborCenterUnits - coolingCoordinate) * star.cellSpacingMeters, axialDepth,
                wallMeters, capMeters, unusedMask);
        }
        if (bisectorDistance < closestEdge) {
            secondEdge = closestEdge;
            closestEdge = bisectorDistance;
        } else if (bisectorDistance < secondEdge) {
            secondEdge = bisectorDistance;
        }
        minimumNeighborPrism = min(minimumNeighborPrism, prismDistance);
        if (winningCap <= 0.0) {
            unshrunkenInside = max(unshrunkenInside, -length(float2(max(bisectorDistance, 0.0), max(-capMeters, 0.0))));
        } else {
            minimumUnshrunkenNeighbor =
                min(minimumUnshrunkenNeighbor, max(max(bisectorDistance, unshrunkenFlank), capMeters));
        }
    }

    const float winningWall = evaluateChamferedPrismIntersectionMeters(
        star.jointHalfWidthMeters - closestEdge, star.jointHalfWidthMeters - secondEdge, star.verticalEdgeBevelMeters);
    float winningPrism = evaluateChamferedPrismIntersectionMeters(winningWall, winningCap, star.columnEdgeBevelMeters);
    float unusedWinningMask = 0.0;
    winningPrism += evaluateCachedTransverseCrackOffsetMeters(
        star.winningCrack, winningDeltaMeters, winningAxialDepth, winningWall, winningCap, unusedWinningMask);

    const float shrunkenColonnade = min(winningPrism, minimumNeighborPrism);
    const float unshrunkenColonnade =
        winningCap <= 0.0 ? max(winningCap, unshrunkenInside) : min(winningCap, minimumUnshrunkenNeighbor);
    const float colonnade = min(shrunkenColonnade, unshrunkenColonnade + star.jointRecessDepthMeters);
    const float watertight = min(colonnade, baseSignedDistance + 2.25);
    const float nearFade = 1.0 - smoothstep(5.0, 10.0, abs(baseSignedDistance));
    const float sculpted = lerp(baseSignedDistance, watertight, nearFade);
    const float cutout = evaluateRoundedBoxSignedDistanceMeters(
        tapPoint - frameUniforms.specimenCenterOffsetAndBaseElevation.xyz,
        frameUniforms.specimenHalfExtentsAndDetailScale.xyz, 0.05);
    return polynomialSmoothMax(sculpted, cutout, 0.025);
}
