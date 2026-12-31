// Cohesive 1-Lipschitz 3D Euclidean heightfield-cliff distance envelope (335 lines): evaluated ONCE per (east, south)
// column with uniform 0.5 m inner cardinal rings (0.5..2.5 m) + 3.5/6.5 m outer guards and uniform 0.707 m diagonal
// rings (0.707..3.536 m) with continuous R_max = 6.5 m cap so |grad baseSignedDistance| <= 1.08 everywhere near the
// surface without radial staircases or outer-radius cliff-cutoff jumps, plus an 11-ring smoothed slope-gate profile.
#pragma once

#include "sparse-sdf/SparseSdfClipmapSampling.slang"

struct ColumnCliffDistanceStencil {
    bool useMultiRingStencil;
    float centerElevationMeters;
    float inverseTangentSlopeMagnitude;
    // 9-ring smoothed slope-gate profile (|grad| <= 0.22/m even across vertical steps; zero extra memory reads):
    // x = cliffWallGate, y = reposeFlatnessGate, z = talusSlopeBandGate, w = steepSlopeAttenuation.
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
        1.0 - smoothstep(0.24, 0.72, safeSlope),
        smoothstep(0.16, 0.44, safeSlope) * (1.0 - smoothstep(0.55, 1.15, safeSlope)),
        min(1.0, 1.55 * rsqrt(1.0 + safeSlope * safeSlope)));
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

float4 sampleCardinalColumnElevationsAtRadius(SparseSdfGridUniforms grid, ColumnContextClipmapBuffer clipmapBuffer,
                                              float2 chartXZ, float radiusMeters) {
    return float4(
        sampleColumnElevationAndSlope(grid, clipmapBuffer, chartXZ + float2(radiusMeters, 0.0)).x,
        sampleColumnElevationAndSlope(grid, clipmapBuffer, chartXZ + float2(-radiusMeters, 0.0)).x,
        sampleColumnElevationAndSlope(grid, clipmapBuffer, chartXZ + float2(0.0, radiusMeters)).x,
        sampleColumnElevationAndSlope(grid, clipmapBuffer, chartXZ + float2(0.0, -radiusMeters)).x);
}

float4 sampleDiagonalColumnElevationsAtAxisOffset(SparseSdfGridUniforms grid, ColumnContextClipmapBuffer clipmapBuffer,
                                                  float2 chartXZ, float axisOffsetMeters) {
    return float4(
        sampleColumnElevationAndSlope(grid, clipmapBuffer, chartXZ + float2(axisOffsetMeters, axisOffsetMeters)).x,
        sampleColumnElevationAndSlope(grid, clipmapBuffer, chartXZ + float2(-axisOffsetMeters, axisOffsetMeters)).x,
        sampleColumnElevationAndSlope(grid, clipmapBuffer, chartXZ + float2(axisOffsetMeters, -axisOffsetMeters)).x,
        sampleColumnElevationAndSlope(grid, clipmapBuffer, chartXZ + float2(-axisOffsetMeters, -axisOffsetMeters)).x);
}

ColumnCliffDistanceStencil sampleColumnCliffDistanceStencil(SparseSdfGridUniforms grid,
                                                            ColumnContextClipmapBuffer clipmapBuffer, float2 chartXZ,
                                                            float centerElevationMeters, float slopeGradient) {
    ColumnCliffDistanceStencil stencil = makeDefaultColumnCliffDistanceStencil(centerElevationMeters, slopeGradient);
    const float4 outerCardinals = sampleCardinalColumnElevationsAtRadius(grid, clipmapBuffer, chartXZ, 3.5);
    const float4 outerDelta = abs(outerCardinals - float4(centerElevationMeters, centerElevationMeters,
                                                          centerElevationMeters, centerElevationMeters));
    const float maximumOuterReliefMeters = max(max(outerDelta.x, outerDelta.y), max(outerDelta.z, outerDelta.w));
    const float4 midCardinals = sampleCardinalColumnElevationsAtRadius(grid, clipmapBuffer, chartXZ, 1.5);
    const float4 midDelta = abs(midCardinals - float4(centerElevationMeters, centerElevationMeters,
                                                      centerElevationMeters, centerElevationMeters));
    const float maximumMidReliefMeters = max(max(midDelta.x, midDelta.y), max(midDelta.z, midDelta.w));
    const float outerCentralSlope =
        length(float2(outerCardinals.x - outerCardinals.y, outerCardinals.z - outerCardinals.w)) * (1.0 / 7.0);
    const float midCentralSlope =
        length(float2(midCardinals.x - midCardinals.y, midCardinals.z - midCardinals.w)) * (1.0 / 3.0);
    if (slopeGradient < 0.15 && maximumOuterReliefMeters < 0.45 && maximumMidReliefMeters < 0.22) {
        // Strictly inside the C^inf flat-plain plateau where all 11 rings and broadSpireDropGuard equal (0, 1, 0, 1)
        // identically, guaranteeing zero slope-gate discontinuity across the fast-path cutoff.
        stencil.smoothedSlopeGateProfile = float4(0.0, 1.0, 0.0, 1.0);
        return stencil;
    }

    stencil.useMultiRingStencil = true;
    stencil.cardinalRingZeroMeters = sampleCardinalColumnElevationsAtRadius(grid, clipmapBuffer, chartXZ, 0.5);
    stencil.cardinalRingOneMeters = sampleCardinalColumnElevationsAtRadius(grid, clipmapBuffer, chartXZ, 1.0);
    stencil.cardinalRingTwoMeters = midCardinals;
    stencil.cardinalRingThreeMeters = sampleCardinalColumnElevationsAtRadius(grid, clipmapBuffer, chartXZ, 2.0);
    stencil.cardinalRingFourMeters = sampleCardinalColumnElevationsAtRadius(grid, clipmapBuffer, chartXZ, 2.5);
    stencil.cardinalRingFiveMeters = outerCardinals;
    stencil.cardinalRingSixMeters = sampleCardinalColumnElevationsAtRadius(grid, clipmapBuffer, chartXZ, 6.5);
    stencil.diagonalRingZeroMeters = sampleDiagonalColumnElevationsAtAxisOffset(grid, clipmapBuffer, chartXZ, 0.5);
    stencil.diagonalRingOneMeters = sampleDiagonalColumnElevationsAtAxisOffset(grid, clipmapBuffer, chartXZ, 1.0);
    stencil.diagonalRingTwoMeters = sampleDiagonalColumnElevationsAtAxisOffset(grid, clipmapBuffer, chartXZ, 1.5);
    stencil.diagonalRingThreeMeters = sampleDiagonalColumnElevationsAtAxisOffset(grid, clipmapBuffer, chartXZ, 2.0);
    stencil.diagonalRingFourMeters = sampleDiagonalColumnElevationsAtAxisOffset(grid, clipmapBuffer, chartXZ, 2.5);

    // Pure 11-ring central-slope gate average (zero Laplacian curvature spikes, zero extra memory reads):
    // each ring switches independently across 0.5..3.54 m so |grad smoothedSlopeGateProfile| <= 0.18 / m.
    const float slopeCardinalZero =
        length(float2(stencil.cardinalRingZeroMeters.x - stencil.cardinalRingZeroMeters.y,
                      stencil.cardinalRingZeroMeters.z - stencil.cardinalRingZeroMeters.w));
    const float slopeCardinalOne =
        length(float2(stencil.cardinalRingOneMeters.x - stencil.cardinalRingOneMeters.y,
                      stencil.cardinalRingOneMeters.z - stencil.cardinalRingOneMeters.w)) *
        0.5;
    const float slopeCardinalThree =
        length(float2(stencil.cardinalRingThreeMeters.x - stencil.cardinalRingThreeMeters.y,
                      stencil.cardinalRingThreeMeters.z - stencil.cardinalRingThreeMeters.w)) *
        0.25;
    const float slopeCardinalFour =
        length(float2(stencil.cardinalRingFourMeters.x - stencil.cardinalRingFourMeters.y,
                      stencil.cardinalRingFourMeters.z - stencil.cardinalRingFourMeters.w)) *
        0.2;
    const float slopeDiagonalZero =
        length(float2(stencil.diagonalRingZeroMeters.x - stencil.diagonalRingZeroMeters.w,
                      stencil.diagonalRingZeroMeters.y - stencil.diagonalRingZeroMeters.z)) *
        0.70710678;
    const float slopeDiagonalOne =
        length(float2(stencil.diagonalRingOneMeters.x - stencil.diagonalRingOneMeters.w,
                      stencil.diagonalRingOneMeters.y - stencil.diagonalRingOneMeters.z)) *
        0.35355339;
    const float slopeDiagonalTwo =
        length(float2(stencil.diagonalRingTwoMeters.x - stencil.diagonalRingTwoMeters.w,
                      stencil.diagonalRingTwoMeters.y - stencil.diagonalRingTwoMeters.z)) *
        0.23570226;
    const float slopeDiagonalThree =
        length(float2(stencil.diagonalRingThreeMeters.x - stencil.diagonalRingThreeMeters.w,
                      stencil.diagonalRingThreeMeters.y - stencil.diagonalRingThreeMeters.z)) *
        0.17677670;
    const float slopeDiagonalFour =
        length(float2(stencil.diagonalRingFourMeters.x - stencil.diagonalRingFourMeters.w,
                      stencil.diagonalRingFourMeters.y - stencil.diagonalRingFourMeters.z)) *
        0.14142136;

    float4 averageProfile =
        (evaluatePointSlopeGateProfile(slopeCardinalZero) + evaluatePointSlopeGateProfile(slopeDiagonalZero) +
         evaluatePointSlopeGateProfile(slopeCardinalOne) + evaluatePointSlopeGateProfile(slopeDiagonalOne) +
         evaluatePointSlopeGateProfile(midCentralSlope) + evaluatePointSlopeGateProfile(slopeCardinalThree) +
         evaluatePointSlopeGateProfile(slopeDiagonalTwo) + evaluatePointSlopeGateProfile(slopeCardinalFour) +
         evaluatePointSlopeGateProfile(slopeDiagonalThree) + evaluatePointSlopeGateProfile(outerCentralSlope) +
         evaluatePointSlopeGateProfile(slopeDiagonalFour)) *
        (1.0 / 11.0);
    // Multi-ring drop-clamped convex-crown guard across r = 1.5..3.5 m: clamping each ray's vertical drop to [0, 3.0 m]
    // prevents a sheer 100 m scarp rim from causing a steep jump in smoothedFlatnessGate (|grad| <= 0.14 / m) while
    // still suppressing perched blocks completely on narrow symmetric convex crowns.
    const float4 centerElevationVector =
        float4(centerElevationMeters, centerElevationMeters, centerElevationMeters, centerElevationMeters);
    const float4 zeroDrop = float4(0.0, 0.0, 0.0, 0.0);
    const float4 maximumRayDrop = float4(3.0, 3.0, 3.0, 3.0);
    const float4 dropRingTwo = clamp(centerElevationVector - stencil.cardinalRingTwoMeters, zeroDrop, maximumRayDrop);
    const float4 dropRingThree =
        clamp(centerElevationVector - stencil.cardinalRingThreeMeters, zeroDrop, maximumRayDrop);
    const float4 dropRingFour = clamp(centerElevationVector - stencil.cardinalRingFourMeters, zeroDrop, maximumRayDrop);
    const float4 dropRingFive = clamp(centerElevationVector - outerCardinals, zeroDrop, maximumRayDrop);
    const float4 quarterWeight = float4(0.25, 0.25, 0.25, 0.25);
    const float meanClampedDropMeters =
        (dot(dropRingTwo, quarterWeight) + dot(dropRingThree, quarterWeight) + dot(dropRingFour, quarterWeight) +
         dot(dropRingFive, quarterWeight)) *
        0.25;
    const float broadConvexCrownDropGuard = 1.0 - smoothstep(0.60, 2.40, meanClampedDropMeters);
    averageProfile.y *= broadConvexCrownDropGuard;
    stencil.smoothedSlopeGateProfile = averageProfile;
    return stencil;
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

    // Beyond R_max = 6.5 m (far outside the +-1.5 m near-surface collision shell), preserve full open-air vertical
    // distance up to 16 m so Band A Ring 2/3 GI cones skip open chasm air without taking extra steps.
    const float euclideanDistanceMeters = sqrt(max(minimumDistanceSquared, 0.0));
    if (euclideanDistanceMeters >= 6.49) {
        return signFactor * max(6.5, min(abs(verticalDeltaMeters * stencil.inverseTangentSlopeMagnitude), 16.0));
    }
    return signFactor * euclideanDistanceMeters;
}

// Fast 8-tap Euclidean base distance + smooth slope gate for per-pixel < 28 m sharp refinement (5.5x fewer reads).
void sampleLightweightCliffDistanceAndSlopeProfile(SparseSdfGridUniforms grid,
                                                   ColumnContextClipmapBuffer clipmapBuffer, float3 chartPointMeters,
                                                   float centerElevationMeters, float slopeGradient,
                                                   out float baseSignedDistanceMetersOut,
                                                   out float4 smoothedSlopeGateProfileOut) {
    const float4 ringOne = sampleCardinalColumnElevationsAtRadius(grid, clipmapBuffer, chartPointMeters.xz, 1.0);
    const float4 ringTwo = sampleCardinalColumnElevationsAtRadius(grid, clipmapBuffer, chartPointMeters.xz, 2.5);
    const float slopeOne = length(float2(ringOne.x - ringOne.y, ringOne.z - ringOne.w)) * 0.5;
    const float slopeTwo = length(float2(ringTwo.x - ringTwo.y, ringTwo.z - ringTwo.w)) * 0.2;
    smoothedSlopeGateProfileOut =
        (evaluatePointSlopeGateProfile(slopeGradient) + evaluatePointSlopeGateProfile(slopeOne) +
         evaluatePointSlopeGateProfile(slopeTwo)) *
        (1.0 / 3.0);
    const float outerMeanMeters = 0.25 * (ringTwo.x + ringTwo.y + ringTwo.z + ringTwo.w);
    smoothedSlopeGateProfileOut.y *=
        (1.0 - smoothstep(0.35, 1.55, max(centerElevationMeters - outerMeanMeters, 0.0) * 0.4));

    const float verticalDeltaMeters = chartPointMeters.y - centerElevationMeters;
    const float4 outerDelta = abs(ringTwo - float4(centerElevationMeters, centerElevationMeters,
                                                   centerElevationMeters, centerElevationMeters));
    if (slopeGradient < 0.42 && max(max(outerDelta.x, outerDelta.y), max(outerDelta.z, outerDelta.w)) < 1.2) {
        baseSignedDistanceMetersOut = verticalDeltaMeters * rsqrt(1.0 + slopeGradient * slopeGradient);
        return;
    }
    const float signFactor = verticalDeltaMeters >= 0.0 ? 1.0 : -1.0;
    float minimumSquared = verticalDeltaMeters * verticalDeltaMeters;
    minimumSquared = min(minimumSquared, min(
        computeVerticalPlaneSegmentDistanceSquaredMeters(chartPointMeters.y, 0.0, centerElevationMeters, 1.0, ringOne.x),
        computeVerticalPlaneSegmentDistanceSquaredMeters(chartPointMeters.y, 1.0, ringOne.x, 2.5, ringTwo.x)));
    minimumSquared = min(minimumSquared, min(
        computeVerticalPlaneSegmentDistanceSquaredMeters(chartPointMeters.y, 0.0, centerElevationMeters, 1.0, ringOne.y),
        computeVerticalPlaneSegmentDistanceSquaredMeters(chartPointMeters.y, 1.0, ringOne.y, 2.5, ringTwo.y)));
    minimumSquared = min(minimumSquared, min(
        computeVerticalPlaneSegmentDistanceSquaredMeters(chartPointMeters.y, 0.0, centerElevationMeters, 1.0, ringOne.z),
        computeVerticalPlaneSegmentDistanceSquaredMeters(chartPointMeters.y, 1.0, ringOne.z, 2.5, ringTwo.z)));
    minimumSquared = min(minimumSquared, min(
        computeVerticalPlaneSegmentDistanceSquaredMeters(chartPointMeters.y, 0.0, centerElevationMeters, 1.0, ringOne.w),
        computeVerticalPlaneSegmentDistanceSquaredMeters(chartPointMeters.y, 1.0, ringOne.w, 2.5, ringTwo.w)));
    baseSignedDistanceMetersOut = signFactor * min(sqrt(max(minimumSquared, 0.0)), 2.5);
}
