// VolumeStack Pass 4b primitives: 8-plane convex polyhedron rock blocks and tumbled 6-sided prismatic column segments
// (Quilez 2013 sdHexPrism; docs/credits.md).
#pragma once

#include "sparse-sdf/VolumeStackPrismaticColumns.slang"
#include "sparse-sdf/VolumeStackWarp.slang"

float3 buildSafeOrthonormalTangent(float3 primaryAxisUnit, float3 preferredAxisUnit) {
    float3 projected = preferredAxisUnit - primaryAxisUnit * dot(preferredAxisUnit, primaryAxisUnit);
    const float projectedLength = length(projected);
    if (projectedLength > 1.0e-4) {
        return projected / projectedLength;
    }
    const float3 fallbackAxis = abs(primaryAxisUnit.y) < 0.8 ? float3(0.0, 1.0, 0.0) : float3(1.0, 0.0, 0.0);
    projected = fallbackAxis - primaryAxisUnit * dot(fallbackAxis, primaryAxisUnit);
    return normalize(projected);
}

// Evaluates an 8-plane weathered convex polyhedron rock block (3 oblique cleavage pairs + 2 opposing diagonal spall
// planes with organic bevel rounding; L == 1.0 -> zero boxy concrete-slab silhouettes).
float evaluateConvexPolyhedronRockBlockMeters(float3 localChartOffsetMeters, float3 primaryAxisUnit,
                                              float3 secondaryAxisUnit, float3 tertiaryAxisUnit,
                                              float3 halfExtentsMeters, float edgeBevelMeters, float spallScale,
                                              float secondarySpallScale = 1.06) {
    const float3 obliqueNormalOne = normalize(secondaryAxisUnit + 0.32 * primaryAxisUnit);
    const float3 obliqueNormalTwo = normalize(tertiaryAxisUnit - 0.26 * primaryAxisUnit + 0.24 * secondaryAxisUnit);
    const float3 spallNormal = normalize(primaryAxisUnit * 0.62 + secondaryAxisUnit * 0.54 + tertiaryAxisUnit * 0.57);
    const float3 spallNormalTwo =
        normalize(primaryAxisUnit * 0.58 - secondaryAxisUnit * 0.56 + tertiaryAxisUnit * 0.48);

    float signedDistanceMeters = polynomialSmoothMax(
        abs(dot(localChartOffsetMeters, primaryAxisUnit)) - halfExtentsMeters.x,
        abs(dot(localChartOffsetMeters, obliqueNormalOne)) - halfExtentsMeters.y, edgeBevelMeters);
    signedDistanceMeters = polynomialSmoothMax(
        signedDistanceMeters, abs(dot(localChartOffsetMeters, obliqueNormalTwo)) - halfExtentsMeters.z, edgeBevelMeters);
    const float spallLimitMeters = dot(halfExtentsMeters, float3(0.34, 0.32, 0.30)) * spallScale;
    signedDistanceMeters = polynomialSmoothMax(
        signedDistanceMeters, dot(localChartOffsetMeters, spallNormal) - spallLimitMeters, edgeBevelMeters);
    const float spallLimitTwoMeters = dot(halfExtentsMeters, float3(0.36, 0.30, 0.32)) * secondarySpallScale;
    return polynomialSmoothMax(signedDistanceMeters, dot(localChartOffsetMeters, spallNormalTwo) - spallLimitTwoMeters,
                               edgeBevelMeters);
}

float2 computeSurfaceStaggeredHexagonalCenterUnits(int2 cellCoordinate, uint seedSalt) {
    const float hexagonalRowHeight = 0.8660254;
    const float jitterEast =
        (hashPrismaticCellUnitFloat(int3(cellCoordinate.x, 17, cellCoordinate.y), seedSalt ^ 0x31u) - 0.5) * 0.40;
    const float jitterSouth =
        (hashPrismaticCellUnitFloat(int3(cellCoordinate.x, 29, cellCoordinate.y), seedSalt ^ 0x32u) - 0.5) * 0.40;
    const float oddRowShift = (cellCoordinate.y & 1) != 0 ? 0.5 : 0.0;
    return float2(float(cellCoordinate.x) + oddRowShift + 0.5 + jitterEast,
                  (float(cellCoordinate.y) + 0.5) * hexagonalRowHeight + jitterSouth);
}

// Exact 1-Lipschitz hexagonal prism signed distance along local Z axis (Quilez 2013; docs/credits.md).
float evaluateHexagonalPrismSignedDistanceMeters(float3 localPointMeters, float apothemRadiusMeters,
                                                 float halfLengthMeters) {
    const float3 hexagonalConstants = float3(-0.8660254, 0.5, 0.57735027);
    float3 foldedPoint = abs(localPointMeters);
    foldedPoint.xy -= 2.0 * min(dot(hexagonalConstants.xy, foldedPoint.xy), 0.0) * hexagonalConstants.xy;
    const float clampedEdge =
        clamp(foldedPoint.x, -hexagonalConstants.z * apothemRadiusMeters, hexagonalConstants.z * apothemRadiusMeters);
    const float radialSignedDistance =
        length(foldedPoint.xy - float2(clampedEdge, apothemRadiusMeters)) * sign(foldedPoint.y - apothemRadiusMeters);
    const float2 radialAndAxial = float2(radialSignedDistance, foldedPoint.z - halfLengthMeters);
    return min(max(radialAndAxial.x, radialAndAxial.y), 0.0) + length(max(radialAndAxial, float2(0.0, 0.0)));
}

// Evaluates a single surface-anchored tumbled 6-sided broken prismatic column segment resting on base talus slopes.
float evaluateSurfaceAnchoredCollapsedSegmentCellMeters(int2 cellCoordinate, float2 planeCoordinateUnits,
                                                        float cellSpacingMeters, float heightAboveGroundMeters,
                                                        float cosineSlope, float columnRadiusMeters, uint seedSalt) {
    const float presenceHash =
        hashPrismaticCellUnitFloat(int3(cellCoordinate.x, 71, cellCoordinate.y), seedSalt ^ 0x40u);
    if (presenceHash < 0.30) {
        return 1.0e5;
    }
    const float2 centerUnits = computeSurfaceStaggeredHexagonalCenterUnits(cellCoordinate, seedSalt ^ 0x17u);
    const float2 horizontalOffsetMeters = (planeCoordinateUnits - centerUnits) * cellSpacingMeters;
    if (dot(horizontalOffsetMeters, horizontalOffsetMeters) > 42.0) {
        return 1.0e5;
    }

    const float apothemRadiusMeters = clamp(
        columnRadiusMeters * lerp(0.62, 0.90,
                                  hashPrismaticCellUnitFloat(int3(cellCoordinate.x, 73, cellCoordinate.y),
                                                             seedSalt ^ 0x41u)),
        0.36, 0.76);
    const float halfLengthMeters =
        lerp(1.05, 2.25, hashPrismaticCellUnitFloat(int3(cellCoordinate.x, 79, cellCoordinate.y), seedSalt ^ 0x42u));
    const float embedOffsetMeters = lerp(0.32, 0.68,
                                         hashPrismaticCellUnitFloat(int3(cellCoordinate.x, 83, cellCoordinate.y),
                                                                    seedSalt ^ 0x43u)) *
                                    apothemRadiusMeters;
    const float3 localPointMeters = float3(horizontalOffsetMeters.x, heightAboveGroundMeters - embedOffsetMeters,
                                           horizontalOffsetMeters.y);

    const float azimuthRadians =
        hashPrismaticCellUnitFloat(int3(cellCoordinate.x, 89, cellCoordinate.y), seedSalt ^ 0x44u) * 6.2831853;
    const float pitchSlope =
        (hashPrismaticCellUnitFloat(int3(cellCoordinate.x, 97, cellCoordinate.y), seedSalt ^ 0x45u) - 0.5) * 0.42;
    float sineAzimuth;
    float cosineAzimuth;
    sincos(azimuthRadians, sineAzimuth, cosineAzimuth);
    const float3 axisZ = normalize(float3(cosineAzimuth, pitchSlope, sineAzimuth));
    const float3 axisX = buildSafeOrthonormalTangent(axisZ, float3(0.0, 1.0, 0.0));
    const float3 axisY = cross(axisZ, axisX);
    const float3 prismLocalPoint =
        float3(dot(localPointMeters, axisX), dot(localPointMeters, axisY), dot(localPointMeters, axisZ));
    return (evaluateHexagonalPrismSignedDistanceMeters(prismLocalPoint, apothemRadiusMeters, halfLengthMeters) -
            0.014) *
           cosineSlope;
}

struct SurfaceCellPair2D {
    uint activeCellCount;
    int2 primaryCellCoordinate;
    int2 secondaryCellCoordinate;
};

SurfaceCellPair2D makeEmptySurfaceCellPair2D() {
    SurfaceCellPair2D pair;
    pair.activeCellCount = 0u;
    pair.primaryCellCoordinate = int2(0, 0);
    pair.secondaryCellCoordinate = int2(0, 0);
    return pair;
}

void recordCloserSurfaceCell2D(int2 candidateCell, float signedDistanceMeters, inout float primaryDistanceInOut,
                               inout float secondaryDistanceInOut, inout SurfaceCellPair2D pairInOut) {
    if (signedDistanceMeters < primaryDistanceInOut) {
        secondaryDistanceInOut = primaryDistanceInOut;
        pairInOut.secondaryCellCoordinate = pairInOut.primaryCellCoordinate;
        primaryDistanceInOut = signedDistanceMeters;
        pairInOut.primaryCellCoordinate = candidateCell;
        pairInOut.activeCellCount = min(pairInOut.activeCellCount + 1u, 2u);
    } else if (signedDistanceMeters < secondaryDistanceInOut) {
        secondaryDistanceInOut = signedDistanceMeters;
        pairInOut.secondaryCellCoordinate = candidateCell;
        pairInOut.activeCellCount = min(pairInOut.activeCellCount + 1u, 2u);
    }
}
