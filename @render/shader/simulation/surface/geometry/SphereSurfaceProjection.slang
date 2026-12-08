#pragma once

#include "simulation/math/DoubleSingleGeometry.slang"
#include "surface/geometry/constant/SphereSurfaceLayout.inc"
#include "surface/geometry/constant/SphereSurfaceBoundaryBits.inc"

static const float kSphereSurfaceTileCenterInHalfCells = float(DERIVEAN_SPHERE_SURFACE_CELLS_PER_TILE);
#undef DERIVEAN_SPHERE_SURFACE_CELLS_PER_TILE

struct GpuSphereSurfaceTile {
    float4 centerTangents;
    float2 halfCellAngleRadians;
    uint cubeFaceIndex;
    uint faceBoundaryMask;
};

struct SphereSurfaceFaceFrame {
    float3 normal;
    float3 axisU;
    float3 axisV;
};

static const SphereSurfaceFaceFrame kSphereSurfaceFaceFrames[6] = {
#define SPHERE_SURFACE_FACE_AXES(normalX, normalY, normalZ, axisUX, axisUY, axisUZ, axisVX, axisVY, axisVZ) \
    {float3(normalX, normalY, normalZ), float3(axisUX, axisUY, axisUZ), float3(axisVX, axisVY, axisVZ)},
#include "surface/geometry/constant/SphereSurfaceFaceAxes.inc"
#undef SPHERE_SURFACE_FACE_AXES
};

struct SphereSurfaceProjection {
    float2 offsetU;
    float2 offsetV;
    DoubleSingleGeometryVector facePoint;
    float2 facePointLength;
    DoubleSingleGeometryVector direction;
};

float2 sphereSurfaceTangentPolynomial(float2 angle) {
    // At the minimum 16 tiles per face, |angle| <= pi/64. The x^13 remainder is below 1e-18.
    const float2 square = multiplyDoubleSingleGeometry(angle, angle);
    float2 series = float2(8.863235823810101e-3f, -2.939078980190857e-10f);
    series = addDoubleSingleGeometry(float2(2.186948806047440e-2f, 4.756808280603764e-10f), multiplyDoubleSingleGeometry(square, series));
    series = addDoubleSingleGeometry(float2(5.396825447678566e-2f, -5.085316612252200e-10f), multiplyDoubleSingleGeometry(square, series));
    series = addDoubleSingleGeometry(float2(1.333333402872086e-1f, -6.953875253401520e-9f), multiplyDoubleSingleGeometry(square, series));
    series = addDoubleSingleGeometry(float2(3.333333432674408e-1f, -9.934107758624577e-9f), multiplyDoubleSingleGeometry(square, series));
    return addDoubleSingleGeometry(angle, multiplyDoubleSingleGeometry(multiplyDoubleSingleGeometry(angle, square), series));
}

float2 sphereSurfaceTangentOffset(float2 center, float2 angularOffset) {
    const float2 tangentOffset = sphereSurfaceTangentPolynomial(angularOffset);
    return divideDoubleSingleGeometry(
        multiplyDoubleSingleGeometry(
            addDoubleSingleGeometry(float2(1.0, 0.0), multiplyDoubleSingleGeometry(center, center)), tangentOffset),
        addDoubleSingleGeometry(float2(1.0, 0.0), -multiplyDoubleSingleGeometry(center, tangentOffset)));
}

float3 sphereSurfaceFaceToEarthFixed(SphereSurfaceFaceFrame frame, float3 direction) {
    return frame.normal * direction.x + frame.axisU * direction.y + frame.axisV * direction.z;
}

DoubleSingleGeometryVector sphereSurfaceSplitFaceToEarthFixed(SphereSurfaceFaceFrame frame, DoubleSingleGeometryVector direction) {
    return {sphereSurfaceFaceToEarthFixed(frame, direction.high), sphereSurfaceFaceToEarthFixed(frame, direction.low)};
}

float2 sphereSurfaceChartTangent(
    float2 center, float2 offset, uint halfCellCoordinate, uint faceBoundaryMask, uint minimumBit, uint maximumBit
) {
    // At a global chart boundary the normal and edge component are exactly equal
    // in magnitude. Preserve that tie through normalization and host readback.
    if (halfCellCoordinate == 0 && (faceBoundaryMask & minimumBit) != 0) {
        return float2(-1.0, 0.0);
    }
    if (halfCellCoordinate == uint(2.0 * kSphereSurfaceTileCenterInHalfCells) && (faceBoundaryMask & maximumBit) != 0) {
        return float2(1.0, 0.0);
    }
    return addDoubleSingleGeometry(center, offset);
}

// Ronchi et al. (1996), equiangular gnomonic chart. 0 and 128 are tile boundaries,
// even coordinates are vertices, odd coordinates are cell centers.
SphereSurfaceProjection projectSphereSurfaceTile(GpuSphereSurfaceTile tile, uint2 halfCellCoordinate) {
    const float2 offsetU = sphereSurfaceTangentOffset(tile.centerTangents.xy,
        multiplyDoubleSingleGeometry(tile.halfCellAngleRadians, float2(float(halfCellCoordinate.x) - kSphereSurfaceTileCenterInHalfCells, 0.0)));
    const float2 offsetV = sphereSurfaceTangentOffset(tile.centerTangents.zw,
        multiplyDoubleSingleGeometry(tile.halfCellAngleRadians, float2(float(halfCellCoordinate.y) - kSphereSurfaceTileCenterInHalfCells, 0.0)));
    const DoubleSingleGeometryVector facePoint = makeDoubleSingleGeometryVector(
        float2(1.0, 0.0),
        sphereSurfaceChartTangent(tile.centerTangents.xy, offsetU, halfCellCoordinate.x, tile.faceBoundaryMask,
            DERIVEAN_SPHERE_SURFACE_MINIMUM_U, DERIVEAN_SPHERE_SURFACE_MAXIMUM_U),
        sphereSurfaceChartTangent(tile.centerTangents.zw, offsetV, halfCellCoordinate.y, tile.faceBoundaryMask,
            DERIVEAN_SPHERE_SURFACE_MINIMUM_V, DERIVEAN_SPHERE_SURFACE_MAXIMUM_V));
    const float2 pointLength = squareRootDoubleSingleGeometry(dotDoubleSingleGeometryVectors(facePoint, facePoint));
    return {offsetU, offsetV, facePoint, pointLength,
        scaleDoubleSingleGeometryVector(facePoint, divideDoubleSingleGeometry(float2(1.0, 0.0), pointLength))};
}

// The vertices must use the same tile anchor. Compute the difference after normalization
// from the local face-plane offset, retaining well-conditioned chords even at 2^32 cells per face.
// The local offsets remain unsnapped, so the exact chart-edge tangents cannot perturb a tiny chord.
DoubleSingleGeometryVector sphereSurfaceFaceChord(SphereSurfaceProjection first, SphereSurfaceProjection second) {
    const DoubleSingleGeometryVector displacement = makeDoubleSingleGeometryVector(float2(0.0),
        addDoubleSingleGeometry(second.offsetU, -first.offsetU),
        addDoubleSingleGeometry(second.offsetV, -first.offsetV));
    const float2 squareLengthDifference = addDoubleSingleGeometry(
        2.0 * dotDoubleSingleGeometryVectors(first.facePoint, displacement),
        dotDoubleSingleGeometryVectors(displacement, displacement));
    const float2 lengthDifference = divideDoubleSingleGeometry(squareLengthDifference,
        addDoubleSingleGeometry(first.facePointLength, second.facePointLength));
    return scaleDoubleSingleGeometryVector(addDoubleSingleGeometryVectors(displacement,
        scaleDoubleSingleGeometryVector(first.direction, -lengthDifference)),
        divideDoubleSingleGeometry(float2(1.0, 0.0), second.facePointLength));
}

#undef DERIVEAN_SPHERE_SURFACE_MINIMUM_U
#undef DERIVEAN_SPHERE_SURFACE_MAXIMUM_U
#undef DERIVEAN_SPHERE_SURFACE_MINIMUM_V
#undef DERIVEAN_SPHERE_SURFACE_MAXIMUM_V
