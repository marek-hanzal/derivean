#pragma once

#include "simulation/surface/geometry/SphereSurfaceProjection.slang"

float2 sphereSurfaceTriangleSolidAngle(SphereSurfaceProjection first, SphereSurfaceProjection second, SphereSurfaceProjection third) {
    const DoubleSingleGeometryVector chordFirstSecond = sphereSurfaceFaceChord(first, second);
    const DoubleSingleGeometryVector chordFirstThird = sphereSurfaceFaceChord(first, third);
    const DoubleSingleGeometryVector chordSecondThird = sphereSurfaceFaceChord(second, third);

    // Van Oosterom and Strackee (1983), in chord form. Subtract the first vertex inside
    // the determinant and replace each unit-vector dot with 1 - chordLengthSquared/2.
    const float2 determinant = dotDoubleSingleGeometryVectors(first.direction,
        crossDoubleSingleGeometryVectors(chordFirstSecond, chordFirstThird));
    const float2 chordSquareSum = addDoubleSingleGeometry(
        addDoubleSingleGeometry(dotDoubleSingleGeometryVectors(chordFirstSecond, chordFirstSecond),
            dotDoubleSingleGeometryVectors(chordFirstThird, chordFirstThird)),
        dotDoubleSingleGeometryVectors(chordSecondThird, chordSecondThird));
    const float2 denominator = addDoubleSingleGeometry(float2(4.0, 0.0), -0.5 * chordSquareSum);
    const float2 ratio = divideDoubleSingleGeometry(determinant, denominator) * (determinant.x < 0.0 ? -1.0 : 1.0);

    // Denominator is positive within a tile. Even a whole tile at L=4 has ratio < 0.004.
    const float2 square = multiplyDoubleSingleGeometry(ratio, ratio);
    float2 series = float2(-1.428571492433548e-1f, 6.386212003661740e-9f);
    series = addDoubleSingleGeometry(float2(2.000000029802322e-1f, -2.980232283178452e-9f), multiplyDoubleSingleGeometry(square, series));
    series = addDoubleSingleGeometry(float2(-3.333333432674408e-1f, 9.934107758624577e-9f), multiplyDoubleSingleGeometry(square, series));
    return 2.0 * addDoubleSingleGeometry(ratio, multiplyDoubleSingleGeometry(multiplyDoubleSingleGeometry(ratio, square), series));
}

float2 sphereSurfaceQuadrilateralAreaSquareMeters(
    SphereSurfaceProjection minimumBoth, SphereSurfaceProjection maximumU, SphereSurfaceProjection maximumBoth,
    SphereSurfaceProjection maximumV, float2 radiusMeters
) {
    const float2 solidAngle = addDoubleSingleGeometry(
        sphereSurfaceTriangleSolidAngle(minimumBoth, maximumU, maximumBoth),
        sphereSurfaceTriangleSolidAngle(minimumBoth, maximumBoth, maximumV));
    return multiplyDoubleSingleGeometry(multiplyDoubleSingleGeometry(solidAngle, radiusMeters), radiusMeters);
}

float2 sphereSurfaceEdgeLengthMeters(DoubleSingleGeometryVector chord, float2 radiusMeters) {
    const float2 halfLength = 0.5 * squareRootDoubleSingleGeometry(dotDoubleSingleGeometryVectors(chord, chord));
    const float2 square = multiplyDoubleSingleGeometry(halfLength, halfLength);
    // Arc = 2 asin(chord / 2). For any pair in a tile at L >= 4, halfLength < 0.07.
    float2 series = float2(1.735276356339455e-2f, 8.596823808382226e-10f);
    series = addDoubleSingleGeometry(float2(2.237215824425220e-2f, 8.466569112464128e-10f), multiplyDoubleSingleGeometry(square, series));
    series = addDoubleSingleGeometry(float2(3.038194403052330e-2f, 4.139211473574989e-10f), multiplyDoubleSingleGeometry(square, series));
    series = addDoubleSingleGeometry(float2(4.464285820722580e-2f, -1.064368704284391e-9f), multiplyDoubleSingleGeometry(square, series));
    series = addDoubleSingleGeometry(float2(7.500000298023224e-2f, -2.980232283178452e-9f), multiplyDoubleSingleGeometry(square, series));
    series = addDoubleSingleGeometry(float2(1.666666716337204e-1f, -4.967053879312289e-9f), multiplyDoubleSingleGeometry(square, series));
    const float2 angle = 2.0 * addDoubleSingleGeometry(halfLength,
        multiplyDoubleSingleGeometry(multiplyDoubleSingleGeometry(halfLength, square), series));
    return multiplyDoubleSingleGeometry(angle, radiusMeters);
}
