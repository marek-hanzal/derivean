#pragma once

#include "math/type/Vector3Double.hpp"

#include <cmath>

namespace derivean::simulation::math {

inline Vector3Double addVectors(const Vector3Double& firstVector, const Vector3Double& secondVector) noexcept {
    return Vector3Double{
        firstVector.coordinateX + secondVector.coordinateX,
        firstVector.coordinateY + secondVector.coordinateY,
        firstVector.coordinateZ + secondVector.coordinateZ,
    };
}

inline Vector3Double subtractVectors(const Vector3Double& firstVector, const Vector3Double& secondVector) noexcept {
    return Vector3Double{
        firstVector.coordinateX - secondVector.coordinateX,
        firstVector.coordinateY - secondVector.coordinateY,
        firstVector.coordinateZ - secondVector.coordinateZ,
    };
}

inline Vector3Double scaleVector(const Vector3Double& vector, double scalarFactor) noexcept {
    return Vector3Double{
        vector.coordinateX * scalarFactor,
        vector.coordinateY * scalarFactor,
        vector.coordinateZ * scalarFactor,
    };
}

inline double computeDotProduct(const Vector3Double& firstVector, const Vector3Double& secondVector) noexcept {
    return firstVector.coordinateX * secondVector.coordinateX +
           firstVector.coordinateY * secondVector.coordinateY +
           firstVector.coordinateZ * secondVector.coordinateZ;
}

inline Vector3Double computeCrossProduct(const Vector3Double& firstVector, const Vector3Double& secondVector) noexcept {
    return Vector3Double{
        firstVector.coordinateY * secondVector.coordinateZ - firstVector.coordinateZ * secondVector.coordinateY,
        firstVector.coordinateZ * secondVector.coordinateX - firstVector.coordinateX * secondVector.coordinateZ,
        firstVector.coordinateX * secondVector.coordinateY - firstVector.coordinateY * secondVector.coordinateX,
    };
}

inline double computeVectorLengthSquared(const Vector3Double& vector) noexcept {
    return computeDotProduct(vector, vector);
}

inline double computeVectorLength(const Vector3Double& vector) noexcept {
    return std::sqrt(computeVectorLengthSquared(vector));
}

inline Vector3Double normalizeVector(const Vector3Double& vector) noexcept {
    const double length = computeVectorLength(vector);
    if (length <= 0.0) {
        return Vector3Double{0.0, 0.0, 0.0};
    }
    return scaleVector(vector, 1.0 / length);
}

inline Vector3Double projectOntoTangentPlane(const Vector3Double& vector, const Vector3Double& unitNormal) noexcept {
    const double normalComponent = computeDotProduct(vector, unitNormal);
    return subtractVectors(vector, scaleVector(unitNormal, normalComponent));
}

} // namespace derivean::simulation::math
