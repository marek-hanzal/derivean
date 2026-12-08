#pragma once

#include "simulation/DoubleSingleCommon.slang"
#include "simulation/radiation/RadiativeBudgetArithmetic.slang"

float2 addDoubleSingleGeometry(float2 first, float2 second) {
    const float2 leading = splitDoubleSingleSum(first.x, second.x);
    precise float trailing = first.y + second.y;
    precise float correction = leading.y + trailing;
    return splitDoubleSingleSum(leading.x, correction);
}

float2 multiplyDoubleSingleGeometry(float2 first, float2 second) {
    precise float leading = first.x * second.x;
    precise float residual = -computeDoubleSingleProductResidual(leading, 0.0, first.x, second.x);
    precise float crossTerms = first.x * second.y + first.y * second.x;
    precise float correction = residual + crossTerms;
    return splitDoubleSingleSum(leading, correction);
}

float2 divideDoubleSingleGeometry(float2 numerator, float2 denominator) {
    precise float estimate = numerator.x / denominator.x;
    const float2 residual = addDoubleSingleGeometry(numerator,
        -multiplyDoubleSingleGeometry(denominator, float2(estimate, 0.0)));
    return splitDoubleSingleSum(estimate, residual.x / denominator.x);
}

float2 squareRootDoubleSingleGeometry(float2 value) {
    if (value.x == 0.0) {
        return float2(0.0);
    }
    precise float estimate = sqrt(value.x);
    const float2 correction = addDoubleSingleGeometry(value,
        -multiplyDoubleSingleGeometry(float2(estimate, 0.0), float2(estimate, 0.0)));
    return splitDoubleSingleSum(estimate, correction.x / (2.0 * estimate));
}

struct DoubleSingleGeometryVector {
    float3 high;
    float3 low;
};

DoubleSingleGeometryVector makeDoubleSingleGeometryVector(float2 first, float2 second, float2 third) {
    return {float3(first.x, second.x, third.x), float3(first.y, second.y, third.y)};
}

float2 doubleSingleGeometryComponent(DoubleSingleGeometryVector vector, uint component) {
    return float2(vector.high[component], vector.low[component]);
}

DoubleSingleGeometryVector addDoubleSingleGeometryVectors(DoubleSingleGeometryVector first, DoubleSingleGeometryVector second) {
    return makeDoubleSingleGeometryVector(
        addDoubleSingleGeometry(doubleSingleGeometryComponent(first, 0), doubleSingleGeometryComponent(second, 0)),
        addDoubleSingleGeometry(doubleSingleGeometryComponent(first, 1), doubleSingleGeometryComponent(second, 1)),
        addDoubleSingleGeometry(doubleSingleGeometryComponent(first, 2), doubleSingleGeometryComponent(second, 2)));
}

DoubleSingleGeometryVector scaleDoubleSingleGeometryVector(DoubleSingleGeometryVector vector, float2 scalar) {
    return makeDoubleSingleGeometryVector(
        multiplyDoubleSingleGeometry(doubleSingleGeometryComponent(vector, 0), scalar),
        multiplyDoubleSingleGeometry(doubleSingleGeometryComponent(vector, 1), scalar),
        multiplyDoubleSingleGeometry(doubleSingleGeometryComponent(vector, 2), scalar));
}

float2 dotDoubleSingleGeometryVectors(DoubleSingleGeometryVector first, DoubleSingleGeometryVector second) {
    const float2 firstProduct = multiplyDoubleSingleGeometry(
        doubleSingleGeometryComponent(first, 0), doubleSingleGeometryComponent(second, 0));
    const float2 secondProduct = multiplyDoubleSingleGeometry(
        doubleSingleGeometryComponent(first, 1), doubleSingleGeometryComponent(second, 1));
    const float2 thirdProduct = multiplyDoubleSingleGeometry(
        doubleSingleGeometryComponent(first, 2), doubleSingleGeometryComponent(second, 2));
    return addDoubleSingleGeometry(addDoubleSingleGeometry(firstProduct, secondProduct), thirdProduct);
}

float2 crossDoubleSingleGeometryComponent(float2 firstLeft, float2 secondLeft, float2 firstRight, float2 secondRight) {
    return addDoubleSingleGeometry(multiplyDoubleSingleGeometry(firstLeft, secondRight),
        -multiplyDoubleSingleGeometry(secondLeft, firstRight));
}

DoubleSingleGeometryVector crossDoubleSingleGeometryVectors(DoubleSingleGeometryVector first, DoubleSingleGeometryVector second) {
    const float2 firstX = doubleSingleGeometryComponent(first, 0);
    const float2 firstY = doubleSingleGeometryComponent(first, 1);
    const float2 firstZ = doubleSingleGeometryComponent(first, 2);
    const float2 secondX = doubleSingleGeometryComponent(second, 0);
    const float2 secondY = doubleSingleGeometryComponent(second, 1);
    const float2 secondZ = doubleSingleGeometryComponent(second, 2);
    return makeDoubleSingleGeometryVector(
        crossDoubleSingleGeometryComponent(firstY, firstZ, secondY, secondZ),
        crossDoubleSingleGeometryComponent(firstZ, firstX, secondZ, secondX),
        crossDoubleSingleGeometryComponent(firstX, firstY, secondX, secondY));
}
