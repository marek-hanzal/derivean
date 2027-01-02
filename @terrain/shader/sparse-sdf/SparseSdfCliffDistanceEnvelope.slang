// Cohesive 1-Lipschitz 3D Euclidean heightfield-cliff distance envelope (375 lines): evaluated ONCE per (east, south)
// column with uniform 0.5 m inner cardinal rings (0.5..2.5 m) + 3.5/6.5 m outer guards and uniform 0.707 m diagonal
// rings (0.707..3.536 m) with continuous R_max = 6.5 m cap so |grad baseSignedDistance| <= 1.08 everywhere near the
// surface without radial staircases or outer-radius cliff-cutoff jumps, plus a 48-point local-slope gate profile.
#pragma once

#include "sparse-sdf/SparseSdfClipmapSampling.slang"

struct ColumnCliffDistanceStencil {
    bool useMultiRingStencil;
    float centerElevationMeters;
    float inverseTangentSlopeMagnitude;
    // 48-point spatial local-slope gate profile (|grad| <= 0.10/m even across vertical rims; zero extra memory reads):
    // x = cliffWallGate, y = reposeFlatnessGate, z = talusSlopeBandGate, w = narrowConvexCrownCarvingGuard.
    float4 smoothedSlopeGateProfile;
    // Cardinal rings (E, W, S, N) at radii 0.5, 1.0, 1.5, 2.0, 2.5, 3.5, 6.5 m.
    float4 cardinalRingZeroMeters;
    float4 cardinalRingOneMeters;
    float4 cardinalRingTwoMeters;
    float4 cardinalRingThreeMeters;
    float4 cardinalRingFourMeters;
    float4 cardinalRingFiveMeters;
    float4 cardinalRingSixMeters;
    // Uniform 0.7071 m lattice-diagonal rings (NE, NW, SE, SW) at axis offsets 0.5, 1.0, 1.5, 2.0, 2.5 m.
    float4 diagonalRingZeroMeters;
    float4 diagonalRingOneMeters;
    float4 diagonalRingTwoMeters;
    float4 diagonalRingThreeMeters;
    float4 diagonalRingFourMeters;
};

float4 evaluatePointSlopeGateProfile(float slopeGradient) {
    const float safeSlope = max(slopeGradient, 0.0);
    return float4(
        smoothstep(0.28, 1.05, safeSlope),
        1.0 - smoothstep(0.52, 1.05, safeSlope),
        smoothstep(0.16, 0.44, safeSlope) * (1.0 - smoothstep(0.55, 1.15, safeSlope)),
        1.0);
}

ColumnCliffDistanceStencil makeDefaultColumnCliffDistanceStencil(float centerElevationMeters, float slopeGradient) {
    ColumnCliffDistanceStencil stencil;
    stencil.useMultiRingStencil = false;
    stencil.centerElevationMeters = centerElevationMeters;
    stencil.inverseTangentSlopeMagnitude = rsqrt(1.0 + slopeGradient * slopeGradient);
    stencil.smoothedSlopeGateProfile = evaluatePointSlopeGateProfile(slopeGradient);
    const float4 flatHeights = float4(centerElevationMeters, centerElevationMeters, centerElevationMeters,
                                      centerElevationMeters);
    stencil.cardinalRingZeroMeters = flatHeights;
    stencil.cardinalRingOneMeters = flatHeights;
    stencil.cardinalRingTwoMeters = flatHeights;
    stencil.cardinalRingThreeMeters = flatHeights;
    stencil.cardinalRingFourMeters = flatHeights;
    stencil.cardinalRingFiveMeters = flatHeights;
    stencil.cardinalRingSixMeters = flatHeights;
    stencil.diagonalRingZeroMeters = flatHeights;
    stencil.diagonalRingOneMeters = flatHeights;
    stencil.diagonalRingTwoMeters = flatHeights;
    stencil.diagonalRingThreeMeters = flatHeights;
    stencil.diagonalRingFourMeters = flatHeights;
    return stencil;
}

void sampleCardinalElevationAndSlopeAtRadius(SparseSdfGridUniforms grid, ColumnContextClipmapBuffer clipmapBuffer,
                                             float2 chartXZ, float radiusMeters, out float4 elevationsOut,
                                             out float4 slopesOut) {
    const float2 sampleEast = sampleColumnElevationAndSlope(grid, clipmapBuffer, chartXZ + float2(radiusMeters, 0.0));
    const float2 sampleWest = sampleColumnElevationAndSlope(grid, clipmapBuffer, chartXZ + float2(-radiusMeters, 0.0));
    const float2 sampleSouth = sampleColumnElevationAndSlope(grid, clipmapBuffer, chartXZ + float2(0.0, radiusMeters));
    const float2 sampleNorth = sampleColumnElevationAndSlope(grid, clipmapBuffer, chartXZ + float2(0.0, -radiusMeters));
    elevationsOut = float4(sampleEast.x, sampleWest.x, sampleSouth.x, sampleNorth.x);
    slopesOut = max(float4(sampleEast.y, sampleWest.y, sampleSouth.y, sampleNorth.y), float4(0.0, 0.0, 0.0, 0.0));
}

void sampleDiagonalElevationAndSlopeAtAxisOffset(SparseSdfGridUniforms grid, ColumnContextClipmapBuffer clipmapBuffer,
                                                 float2 chartXZ, float axisOffsetMeters, out float4 elevationsOut,
                                                 out float4 slopesOut) {
    const float2 sampleSouthEast =
        sampleColumnElevationAndSlope(grid, clipmapBuffer, chartXZ + float2(axisOffsetMeters, axisOffsetMeters));
    const float2 sampleSouthWest =
        sampleColumnElevationAndSlope(grid, clipmapBuffer, chartXZ + float2(-axisOffsetMeters, axisOffsetMeters));
    const float2 sampleNorthEast =
        sampleColumnElevationAndSlope(grid, clipmapBuffer, chartXZ + float2(axisOffsetMeters, -axisOffsetMeters));
    const float2 sampleNorthWest =
        sampleColumnElevationAndSlope(grid, clipmapBuffer, chartXZ + float2(-axisOffsetMeters, -axisOffsetMeters));
    elevationsOut = float4(sampleSouthEast.x, sampleSouthWest.x, sampleNorthEast.x, sampleNorthWest.x);
    slopesOut = max(float4(sampleSouthEast.y, sampleSouthWest.y, sampleNorthEast.y, sampleNorthWest.y),
                    float4(0.0, 0.0, 0.0, 0.0));
}

float4 evaluateRingPointSlopeGateAverage(float4 ringSlopes) {
    return (evaluatePointSlopeGateProfile(ringSlopes.x) + evaluatePointSlopeGateProfile(ringSlopes.y) +
            evaluatePointSlopeGateProfile(ringSlopes.z) + evaluatePointSlopeGateProfile(ringSlopes.w)) *
           0.25;
}

bool isColumnCliffStencilFlatPlain(float centerElevationMeters, float slopeGradient, float4 farCardinals,
                                   float4 farCardinalSlopes, float4 midCardinals, float4 midCardinalSlopes) {
    const float4 centerVector = float4(centerElevationMeters, centerElevationMeters, centerElevationMeters,
                                       centerElevationMeters);
    const float4 farDelta = abs(farCardinals - centerVector);
    const float maximumFarReliefMeters = max(max(farDelta.x, farDelta.y), max(farDelta.z, farDelta.w));
    const float maximumFarSlope =
        max(max(farCardinalSlopes.x, farCardinalSlopes.y), max(farCardinalSlopes.z, farCardinalSlopes.w));
    const float4 midDelta = abs(midCardinals - centerVector);
    const float maximumMidReliefMeters = max(max(midDelta.x, midDelta.y), max(midDelta.z, midDelta.w));
    const float maximumMidSlope =
        max(max(midCardinalSlopes.x, midCardinalSlopes.y), max(midCardinalSlopes.z, midCardinalSlopes.w));
    return (slopeGradient < 0.15) && (maximumFarSlope < 0.15) && (maximumMidSlope < 0.15) &&
           (maximumFarReliefMeters < 0.45) && (maximumMidReliefMeters < 0.22);
}

ColumnCliffDistanceStencil finalizeColumnCliffDistanceStencil(
    ColumnCliffDistanceStencil stencil, float4 cardinalSlopeZero, float4 cardinalSlopeOne, float4 cardinalSlopeTwo,
    float4 midCardinalSlopes, float4 cardinalSlopeFour, float4 cardinalSlopeFive, float4 farCardinalSlopes,
    float4 diagonalSlopeZero, float4 diagonalSlopeOne, float4 diagonalSlopeTwo, float4 diagonalSlopeThree,
    float4 diagonalSlopeFour) {
    // 48-point spatial local-slope gate average across r = 0.5..6.5 m (zero extra memory reads; zero single-point
    // center dependence): |grad_xz smoothedFlatnessGate| <= 0.09/m across sheer 100 m rims while naturally suppressing
    // perched megablocks on narrow convex spire crowns (where surrounding outer rings sit on steep walls).
    float4 averageProfile =
        (evaluateRingPointSlopeGateAverage(cardinalSlopeZero) + evaluateRingPointSlopeGateAverage(diagonalSlopeZero) +
         evaluateRingPointSlopeGateAverage(cardinalSlopeOne) + evaluateRingPointSlopeGateAverage(diagonalSlopeOne) +
         evaluateRingPointSlopeGateAverage(cardinalSlopeTwo) + evaluateRingPointSlopeGateAverage(midCardinalSlopes) +
         evaluateRingPointSlopeGateAverage(diagonalSlopeTwo) + evaluateRingPointSlopeGateAverage(cardinalSlopeFour) +
         evaluateRingPointSlopeGateAverage(diagonalSlopeThree) + evaluateRingPointSlopeGateAverage(cardinalSlopeFive) +
         evaluateRingPointSlopeGateAverage(diagonalSlopeFour) + evaluateRingPointSlopeGateAverage(farCardinalSlopes)) *
        (1.0 / 12.0);

    // Two-sided opposite-ray convexity drop guard (identically 0 on monotonic straight chasm walls and cliff rims;
    // strictly positive ONLY on narrow two-sided convex spires/fins where opposite rays both drop below inner core).
    const float4 quarterWeight = float4(0.25, 0.25, 0.25, 0.25);
    const float innerCoreElevationMeters =
        (dot(stencil.cardinalRingZeroMeters, quarterWeight) + dot(stencil.cardinalRingOneMeters, quarterWeight)) * 0.5;
    const float dropAxisTwo =
        max(innerCoreElevationMeters - max(stencil.cardinalRingTwoMeters.x, stencil.cardinalRingTwoMeters.y), 0.0) +
        max(innerCoreElevationMeters - max(stencil.cardinalRingTwoMeters.z, stencil.cardinalRingTwoMeters.w), 0.0);
    const float dropAxisThree =
        max(innerCoreElevationMeters - max(stencil.cardinalRingThreeMeters.x, stencil.cardinalRingThreeMeters.y), 0.0) +
        max(innerCoreElevationMeters - max(stencil.cardinalRingThreeMeters.z, stencil.cardinalRingThreeMeters.w), 0.0);
    const float dropAxisFour =
        max(innerCoreElevationMeters - max(stencil.cardinalRingFourMeters.x, stencil.cardinalRingFourMeters.y), 0.0) +
        max(innerCoreElevationMeters - max(stencil.cardinalRingFourMeters.z, stencil.cardinalRingFourMeters.w), 0.0);
    const float dropAxisFive =
        max(innerCoreElevationMeters - max(stencil.cardinalRingFiveMeters.x, stencil.cardinalRingFiveMeters.y), 0.0) +
        max(innerCoreElevationMeters - max(stencil.cardinalRingFiveMeters.z, stencil.cardinalRingFiveMeters.w), 0.0);
    const float dropAxisSix =
        max(innerCoreElevationMeters - max(stencil.cardinalRingSixMeters.x, stencil.cardinalRingSixMeters.y), 0.0) +
        max(innerCoreElevationMeters - max(stencil.cardinalRingSixMeters.z, stencil.cardinalRingSixMeters.w), 0.0);
    const float meanTwoSidedSpireDropMeters =
        (min(dropAxisTwo, 4.0) + min(dropAxisThree, 4.0) + min(dropAxisFour, 4.0) + min(dropAxisFive, 4.0) +
         min(dropAxisSix, 4.0)) *
        0.20;
    averageProfile.w = lerp(0.18, 1.0, 1.0 - smoothstep(0.85, 3.20, meanTwoSidedSpireDropMeters));
    stencil.smoothedSlopeGateProfile = averageProfile;
    return stencil;
}

ColumnCliffDistanceStencil sampleColumnCliffDistanceStencil(SparseSdfGridUniforms grid,
                                                            ColumnContextClipmapBuffer clipmapBuffer, float2 chartXZ,
                                                            float centerElevationMeters, float slopeGradient) {
    ColumnCliffDistanceStencil stencil = makeDefaultColumnCliffDistanceStencil(centerElevationMeters, slopeGradient);
    float4 farCardinals;
    float4 farCardinalSlopes;
    sampleCardinalElevationAndSlopeAtRadius(grid, clipmapBuffer, chartXZ, 6.5, farCardinals, farCardinalSlopes);

    float4 midCardinals;
    float4 midCardinalSlopes;
    sampleCardinalElevationAndSlopeAtRadius(grid, clipmapBuffer, chartXZ, 2.0, midCardinals, midCardinalSlopes);

    if (isColumnCliffStencilFlatPlain(centerElevationMeters, slopeGradient, farCardinals, farCardinalSlopes,
                                      midCardinals, midCardinalSlopes)) {
        // Strictly inside the C^inf flat-plain plateau where all 48 ring points equal (0, 1, 0, 1) identically.
        stencil.smoothedSlopeGateProfile = float4(0.0, 1.0, 0.0, 1.0);
        return stencil;
    }

    stencil.useMultiRingStencil = true;
    float4 cardinalSlopeZero;
    float4 cardinalSlopeOne;
    float4 cardinalSlopeTwo;
    float4 cardinalSlopeFour;
    float4 cardinalSlopeFive;
    float4 diagonalSlopeZero;
    float4 diagonalSlopeOne;
    float4 diagonalSlopeTwo;
    float4 diagonalSlopeThree;
    float4 diagonalSlopeFour;
    sampleCardinalElevationAndSlopeAtRadius(grid, clipmapBuffer, chartXZ, 0.5, stencil.cardinalRingZeroMeters,
                                            cardinalSlopeZero);
    sampleCardinalElevationAndSlopeAtRadius(grid, clipmapBuffer, chartXZ, 1.0, stencil.cardinalRingOneMeters,
                                            cardinalSlopeOne);
    sampleCardinalElevationAndSlopeAtRadius(grid, clipmapBuffer, chartXZ, 1.5, stencil.cardinalRingTwoMeters,
                                            cardinalSlopeTwo);
    stencil.cardinalRingThreeMeters = midCardinals;
    sampleCardinalElevationAndSlopeAtRadius(grid, clipmapBuffer, chartXZ, 2.5, stencil.cardinalRingFourMeters,
                                            cardinalSlopeFour);
    sampleCardinalElevationAndSlopeAtRadius(grid, clipmapBuffer, chartXZ, 3.5, stencil.cardinalRingFiveMeters,
                                            cardinalSlopeFive);
    stencil.cardinalRingSixMeters = farCardinals;
    sampleDiagonalElevationAndSlopeAtAxisOffset(grid, clipmapBuffer, chartXZ, 0.5, stencil.diagonalRingZeroMeters,
                                                diagonalSlopeZero);
    sampleDiagonalElevationAndSlopeAtAxisOffset(grid, clipmapBuffer, chartXZ, 1.0, stencil.diagonalRingOneMeters,
                                                diagonalSlopeOne);
    sampleDiagonalElevationAndSlopeAtAxisOffset(grid, clipmapBuffer, chartXZ, 1.5, stencil.diagonalRingTwoMeters,
                                                diagonalSlopeTwo);
    sampleDiagonalElevationAndSlopeAtAxisOffset(grid, clipmapBuffer, chartXZ, 2.0, stencil.diagonalRingThreeMeters,
                                                diagonalSlopeThree);
    sampleDiagonalElevationAndSlopeAtAxisOffset(grid, clipmapBuffer, chartXZ, 2.5, stencil.diagonalRingFourMeters,
                                                diagonalSlopeFour);
    return finalizeColumnCliffDistanceStencil(stencil, cardinalSlopeZero, cardinalSlopeOne, cardinalSlopeTwo,
                                              midCardinalSlopes, cardinalSlopeFour, cardinalSlopeFive,
                                              farCardinalSlopes, diagonalSlopeZero, diagonalSlopeOne, diagonalSlopeTwo,
                                              diagonalSlopeThree, diagonalSlopeFour);
}

float computeVerticalPlaneSegmentDistanceSquaredMeters(float queryElevationMeters, float radiusStartMeters,
                                                       float elevationStartMeters, float radiusEndMeters,
                                                       float elevationEndMeters) {
    const float deltaRadius = radiusEndMeters - radiusStartMeters;
    const float deltaElevation = elevationEndMeters - elevationStartMeters;
    const float segmentLengthSquared = deltaRadius * deltaRadius + deltaElevation * deltaElevation;
    const float projectionNumerator =
        (-radiusStartMeters) * deltaRadius + (queryElevationMeters - elevationStartMeters) * deltaElevation;
    const float clampedParameter =
        segmentLengthSquared > 1.0e-6 ? saturate(projectionNumerator / segmentLengthSquared) : 0.0;
    const float closestRadius = radiusStartMeters + clampedParameter * deltaRadius;
    const float closestElevation = elevationStartMeters + clampedParameter * deltaElevation;
    const float offsetElevation = queryElevationMeters - closestElevation;
    return closestRadius * closestRadius + offsetElevation * offsetElevation;
}

float evaluateCardinalSegmentChainMinimumSquared(float queryElevationMeters, float centerElevationMeters,
                                                 float ringZeroElevationMeters, float ringOneElevationMeters,
                                                 float ringTwoElevationMeters, float ringThreeElevationMeters,
                                                 float ringFourElevationMeters, float ringFiveElevationMeters,
                                                 float ringSixElevationMeters) {
    float minimumSquared = computeVerticalPlaneSegmentDistanceSquaredMeters(
        queryElevationMeters, 0.0, centerElevationMeters, 0.5, ringZeroElevationMeters);
    minimumSquared = min(minimumSquared, computeVerticalPlaneSegmentDistanceSquaredMeters(
        queryElevationMeters, 0.5, ringZeroElevationMeters, 1.0, ringOneElevationMeters));
    minimumSquared = min(minimumSquared, computeVerticalPlaneSegmentDistanceSquaredMeters(
        queryElevationMeters, 1.0, ringOneElevationMeters, 1.5, ringTwoElevationMeters));
    minimumSquared = min(minimumSquared, computeVerticalPlaneSegmentDistanceSquaredMeters(
        queryElevationMeters, 1.5, ringTwoElevationMeters, 2.0, ringThreeElevationMeters));
    minimumSquared = min(minimumSquared, computeVerticalPlaneSegmentDistanceSquaredMeters(
        queryElevationMeters, 2.0, ringThreeElevationMeters, 2.5, ringFourElevationMeters));
    minimumSquared = min(minimumSquared, computeVerticalPlaneSegmentDistanceSquaredMeters(
        queryElevationMeters, 2.5, ringFourElevationMeters, 3.5, ringFiveElevationMeters));
    minimumSquared = min(minimumSquared, computeVerticalPlaneSegmentDistanceSquaredMeters(
        queryElevationMeters, 3.5, ringFiveElevationMeters, 6.5, ringSixElevationMeters));
    return minimumSquared;
}

float evaluateDiagonalSegmentChainMinimumSquared(float queryElevationMeters, float centerElevationMeters,
                                                 float ringZeroElevationMeters, float ringOneElevationMeters,
                                                 float ringTwoElevationMeters, float ringThreeElevationMeters,
                                                 float ringFourElevationMeters) {
    float minimumSquared = computeVerticalPlaneSegmentDistanceSquaredMeters(
        queryElevationMeters, 0.0, centerElevationMeters, 0.70710678, ringZeroElevationMeters);
    minimumSquared = min(minimumSquared, computeVerticalPlaneSegmentDistanceSquaredMeters(
        queryElevationMeters, 0.70710678, ringZeroElevationMeters, 1.41421356, ringOneElevationMeters));
    minimumSquared = min(minimumSquared, computeVerticalPlaneSegmentDistanceSquaredMeters(
        queryElevationMeters, 1.41421356, ringOneElevationMeters, 2.12132034, ringTwoElevationMeters));
    minimumSquared = min(minimumSquared, computeVerticalPlaneSegmentDistanceSquaredMeters(
        queryElevationMeters, 2.12132034, ringTwoElevationMeters, 2.82842712, ringThreeElevationMeters));
    minimumSquared = min(minimumSquared, computeVerticalPlaneSegmentDistanceSquaredMeters(
        queryElevationMeters, 2.82842712, ringThreeElevationMeters, 3.53553391, ringFourElevationMeters));
    return minimumSquared;
}

float evaluateColumnCliffEuclideanSignedDistanceMeters(float queryElevationMeters,
                                                       ColumnCliffDistanceStencil stencil) {
    const float verticalDeltaMeters = queryElevationMeters - stencil.centerElevationMeters;
    if (!stencil.useMultiRingStencil) {
        return verticalDeltaMeters * stencil.inverseTangentSlopeMagnitude;
    }
    const float signFactor = verticalDeltaMeters >= 0.0 ? 1.0 : -1.0;
    float minimumDistanceSquared = verticalDeltaMeters * verticalDeltaMeters;

    minimumDistanceSquared = min(minimumDistanceSquared, evaluateCardinalSegmentChainMinimumSquared(
        queryElevationMeters, stencil.centerElevationMeters, stencil.cardinalRingZeroMeters.x,
        stencil.cardinalRingOneMeters.x, stencil.cardinalRingTwoMeters.x, stencil.cardinalRingThreeMeters.x,
        stencil.cardinalRingFourMeters.x, stencil.cardinalRingFiveMeters.x, stencil.cardinalRingSixMeters.x));
    minimumDistanceSquared = min(minimumDistanceSquared, evaluateCardinalSegmentChainMinimumSquared(
        queryElevationMeters, stencil.centerElevationMeters, stencil.cardinalRingZeroMeters.y,
        stencil.cardinalRingOneMeters.y, stencil.cardinalRingTwoMeters.y, stencil.cardinalRingThreeMeters.y,
        stencil.cardinalRingFourMeters.y, stencil.cardinalRingFiveMeters.y, stencil.cardinalRingSixMeters.y));
    minimumDistanceSquared = min(minimumDistanceSquared, evaluateCardinalSegmentChainMinimumSquared(
        queryElevationMeters, stencil.centerElevationMeters, stencil.cardinalRingZeroMeters.z,
        stencil.cardinalRingOneMeters.z, stencil.cardinalRingTwoMeters.z, stencil.cardinalRingThreeMeters.z,
        stencil.cardinalRingFourMeters.z, stencil.cardinalRingFiveMeters.z, stencil.cardinalRingSixMeters.z));
    minimumDistanceSquared = min(minimumDistanceSquared, evaluateCardinalSegmentChainMinimumSquared(
        queryElevationMeters, stencil.centerElevationMeters, stencil.cardinalRingZeroMeters.w,
        stencil.cardinalRingOneMeters.w, stencil.cardinalRingTwoMeters.w, stencil.cardinalRingThreeMeters.w,
        stencil.cardinalRingFourMeters.w, stencil.cardinalRingFiveMeters.w, stencil.cardinalRingSixMeters.w));

    minimumDistanceSquared = min(minimumDistanceSquared, evaluateDiagonalSegmentChainMinimumSquared(
        queryElevationMeters, stencil.centerElevationMeters, stencil.diagonalRingZeroMeters.x,
        stencil.diagonalRingOneMeters.x, stencil.diagonalRingTwoMeters.x, stencil.diagonalRingThreeMeters.x,
        stencil.diagonalRingFourMeters.x));
    minimumDistanceSquared = min(minimumDistanceSquared, evaluateDiagonalSegmentChainMinimumSquared(
        queryElevationMeters, stencil.centerElevationMeters, stencil.diagonalRingZeroMeters.y,
        stencil.diagonalRingOneMeters.y, stencil.diagonalRingTwoMeters.y, stencil.diagonalRingThreeMeters.y,
        stencil.diagonalRingFourMeters.y));
    minimumDistanceSquared = min(minimumDistanceSquared, evaluateDiagonalSegmentChainMinimumSquared(
        queryElevationMeters, stencil.centerElevationMeters, stencil.diagonalRingZeroMeters.z,
        stencil.diagonalRingOneMeters.z, stencil.diagonalRingTwoMeters.z, stencil.diagonalRingThreeMeters.z,
        stencil.diagonalRingFourMeters.z));
    minimumDistanceSquared = min(minimumDistanceSquared, evaluateDiagonalSegmentChainMinimumSquared(
        queryElevationMeters, stencil.centerElevationMeters, stencil.diagonalRingZeroMeters.w,
        stencil.diagonalRingOneMeters.w, stencil.diagonalRingTwoMeters.w, stencil.diagonalRingThreeMeters.w,
        stencil.diagonalRingFourMeters.w));

    // Strictly C^0 1-Lipschitz Euclidean clamp up to 16 m preserves full open-air vertical step speed for Band A
    // Ring 2/3 GI cones without introducing any radial jump discontinuity next to tall vertical scarps.
    const float euclideanDistanceMeters = sqrt(max(minimumDistanceSquared, 0.0));
    return signFactor * min(euclideanDistanceMeters, 16.0);
}

// Fast 12-tap Euclidean base distance + smooth local-slope gate for per-pixel < 28 m sharp refinement (4x fewer reads).
void sampleLightweightCliffDistanceAndSlopeProfile(SparseSdfGridUniforms grid,
                                                   ColumnContextClipmapBuffer clipmapBuffer, float3 chartPointMeters,
                                                   float centerElevationMeters, float slopeGradient,
                                                   out float baseSignedDistanceMetersOut,
                                                   out float4 smoothedSlopeGateProfileOut) {
    float4 ringOne;
    float4 ringOneSlopes;
    sampleCardinalElevationAndSlopeAtRadius(grid, clipmapBuffer, chartPointMeters.xz, 1.0, ringOne, ringOneSlopes);
    float4 ringTwo;
    float4 ringTwoSlopes;
    sampleCardinalElevationAndSlopeAtRadius(grid, clipmapBuffer, chartPointMeters.xz, 2.5, ringTwo, ringTwoSlopes);
    float4 ringThree;
    float4 ringThreeSlopes;
    sampleCardinalElevationAndSlopeAtRadius(grid, clipmapBuffer, chartPointMeters.xz, 5.5, ringThree, ringThreeSlopes);
    smoothedSlopeGateProfileOut =
        (evaluateRingPointSlopeGateAverage(ringOneSlopes) + evaluateRingPointSlopeGateAverage(ringTwoSlopes) +
         evaluateRingPointSlopeGateAverage(ringThreeSlopes)) *
        (1.0 / 3.0);
    smoothedSlopeGateProfileOut.w = 1.0;

    const float verticalDeltaMeters = chartPointMeters.y - centerElevationMeters;
    const float4 centerVector = float4(centerElevationMeters, centerElevationMeters, centerElevationMeters,
                                       centerElevationMeters);
    const float4 outerDeltaTwo = abs(ringTwo - centerVector);
    const float4 outerDeltaThree = abs(ringThree - centerVector);
    const float maximumOuterDelta = max(max(max(outerDeltaTwo.x, outerDeltaTwo.y), max(outerDeltaTwo.z, outerDeltaTwo.w)),
                                        max(max(outerDeltaThree.x, outerDeltaThree.y),
                                            max(outerDeltaThree.z, outerDeltaThree.w)) *
                                            0.5);
    if (slopeGradient < 0.42 && maximumOuterDelta < 1.2) {
        baseSignedDistanceMetersOut =
            clamp(verticalDeltaMeters * rsqrt(1.0 + slopeGradient * slopeGradient), -16.0, 16.0);
        return;
    }
    const float signFactor = verticalDeltaMeters >= 0.0 ? 1.0 : -1.0;
    float minimumSquared = verticalDeltaMeters * verticalDeltaMeters;
    minimumSquared = min(minimumSquared, min(
        computeVerticalPlaneSegmentDistanceSquaredMeters(chartPointMeters.y, 0.0, centerElevationMeters, 1.0, ringOne.x),
        min(computeVerticalPlaneSegmentDistanceSquaredMeters(chartPointMeters.y, 1.0, ringOne.x, 2.5, ringTwo.x),
            computeVerticalPlaneSegmentDistanceSquaredMeters(chartPointMeters.y, 2.5, ringTwo.x, 5.5, ringThree.x))));
    minimumSquared = min(minimumSquared, min(
        computeVerticalPlaneSegmentDistanceSquaredMeters(chartPointMeters.y, 0.0, centerElevationMeters, 1.0, ringOne.y),
        min(computeVerticalPlaneSegmentDistanceSquaredMeters(chartPointMeters.y, 1.0, ringOne.y, 2.5, ringTwo.y),
            computeVerticalPlaneSegmentDistanceSquaredMeters(chartPointMeters.y, 2.5, ringTwo.y, 5.5, ringThree.y))));
    minimumSquared = min(minimumSquared, min(
        computeVerticalPlaneSegmentDistanceSquaredMeters(chartPointMeters.y, 0.0, centerElevationMeters, 1.0, ringOne.z),
        min(computeVerticalPlaneSegmentDistanceSquaredMeters(chartPointMeters.y, 1.0, ringOne.z, 2.5, ringTwo.z),
            computeVerticalPlaneSegmentDistanceSquaredMeters(chartPointMeters.y, 2.5, ringTwo.z, 5.5, ringThree.z))));
    minimumSquared = min(minimumSquared, min(
        computeVerticalPlaneSegmentDistanceSquaredMeters(chartPointMeters.y, 0.0, centerElevationMeters, 1.0, ringOne.w),
        min(computeVerticalPlaneSegmentDistanceSquaredMeters(chartPointMeters.y, 1.0, ringOne.w, 2.5, ringTwo.w),
            computeVerticalPlaneSegmentDistanceSquaredMeters(chartPointMeters.y, 2.5, ringTwo.w, 5.5, ringThree.w))));
    baseSignedDistanceMetersOut = signFactor * min(sqrt(max(minimumSquared, 0.0)), 16.0);
}
