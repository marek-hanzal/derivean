#pragma once

#include "math/fn/Vector3DoubleOperations.hpp"
#include "math/schema/Vector3Double.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::math {

// Parallel-transports a vector tangent to sourceNormalUnit onto the tangent plane of targetNormalUnit
// along the minimal great-circle geodesic (exact orthogonal isometry on the unit sphere).
[[nodiscard]] inline Vector3Double transportTangentVectorAlongGeodesic(const Vector3Double& tangentVector,
                                                                       const Vector3Double& sourceNormalUnit,
                                                                       const Vector3Double& targetNormalUnit) noexcept {
    const double cosineAngle = std::clamp(computeDotProduct(sourceNormalUnit, targetNormalUnit), -1.0, 1.0);
    const double onePlusCosine = 1.0 + cosineAngle;
    if (onePlusCosine <= 1.0e-12) {
        return scaleVector(tangentVector, -1.0);
    }
    const Vector3Double normalSum = addVectors(sourceNormalUnit, targetNormalUnit);
    const double targetProjection = computeDotProduct(tangentVector, targetNormalUnit);
    return subtractVectors(tangentVector, scaleVector(normalSum, targetProjection / onePlusCosine));
}

// Rotates a 3D vector around unit axis axisUnit by angleRadians using Rodrigues' rotation formula.
[[nodiscard]] inline Vector3Double rotateVectorAroundUnitAxis(const Vector3Double& vectorToRotate,
                                                              const Vector3Double& axisUnit,
                                                              double angleRadians) noexcept {
    const double cosineAngle = std::cos(angleRadians);
    const double sineAngle = std::sin(angleRadians);
    const Vector3Double crossProduct = computeCrossProduct(axisUnit, vectorToRotate);
    const double axialProjection = computeDotProduct(axisUnit, vectorToRotate);
    return addVectors(addVectors(scaleVector(vectorToRotate, cosineAngle), scaleVector(crossProduct, sineAngle)),
                      scaleVector(axisUnit, axialProjection * (1.0 - cosineAngle)));
}

// Applies the minimal geodesic SO(3) rotation mapping sourceNormalUnit onto targetNormalUnit to any 3D vector.
[[nodiscard]] inline Vector3Double rotateVectorFromUnitToUnit(const Vector3Double& vectorToRotate,
                                                              const Vector3Double& sourceNormalUnit,
                                                              const Vector3Double& targetNormalUnit) noexcept {
    const double cosineAngle = std::clamp(computeDotProduct(sourceNormalUnit, targetNormalUnit), -1.0, 1.0);
    const double onePlusCosine = 1.0 + cosineAngle;
    if (onePlusCosine <= 1.0e-12) {
        const Vector3Double referenceAxis =
            std::abs(sourceNormalUnit.coordinateX) < 0.9 ? Vector3Double{1.0, 0.0, 0.0} : Vector3Double{0.0, 1.0, 0.0};
        const Vector3Double orthogonalAxisUnit = normalizeVector(computeCrossProduct(sourceNormalUnit, referenceAxis));
        const double axisProjection = computeDotProduct(vectorToRotate, orthogonalAxisUnit);
        return subtractVectors(scaleVector(orthogonalAxisUnit, 2.0 * axisProjection), vectorToRotate);
    }
    const double radialComponent = computeDotProduct(vectorToRotate, sourceNormalUnit);
    const Vector3Double tangentComponent =
        subtractVectors(vectorToRotate, scaleVector(sourceNormalUnit, radialComponent));
    const Vector3Double transportedTangent =
        transportTangentVectorAlongGeodesic(tangentComponent, sourceNormalUnit, targetNormalUnit);
    return addVectors(scaleVector(targetNormalUnit, radialComponent), transportedTangent);
}

} // namespace derivean::simulation::math
