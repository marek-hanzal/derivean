#pragma once

#include "math/schema/Vector3Double.hpp"
#include "tectonic-plates/schema/SymmetricTensor3x3.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::tectonicPlates {

// Accumulates w * (|r|^2 * I - r * r^T) into a spherical plate rotational resistance or inertia tensor.
inline void accumulateRotationResistanceTensor(SymmetricTensor3x3& tensor, const math::Vector3Double& positionMeters,
                                               double weight) noexcept {
    const double coordinateX = positionMeters.coordinateX;
    const double coordinateY = positionMeters.coordinateY;
    const double coordinateZ = positionMeters.coordinateZ;
    tensor.element00 += weight * (coordinateY * coordinateY + coordinateZ * coordinateZ);
    tensor.element01 -= weight * (coordinateX * coordinateY);
    tensor.element02 -= weight * (coordinateX * coordinateZ);
    tensor.element11 += weight * (coordinateX * coordinateX + coordinateZ * coordinateZ);
    tensor.element12 -= weight * (coordinateY * coordinateZ);
    tensor.element22 += weight * (coordinateX * coordinateX + coordinateY * coordinateY);
}

// Accumulates exact finite-disk normal-axis rotational drag c * (A^2 / (2 * pi)) * (n * n^T) for a cell of finite
// area A with unit surface normal n, keeping even a single-cell floating solid floe strictly SPD.
inline void accumulateFiniteCellNormalResistanceTensor(SymmetricTensor3x3& tensor,
                                                       const math::Vector3Double& unitDirection,
                                                       double normalSpinWeight) noexcept {
    const double coordinateX = unitDirection.coordinateX;
    const double coordinateY = unitDirection.coordinateY;
    const double coordinateZ = unitDirection.coordinateZ;
    tensor.element00 += normalSpinWeight * coordinateX * coordinateX;
    tensor.element01 += normalSpinWeight * coordinateX * coordinateY;
    tensor.element02 += normalSpinWeight * coordinateX * coordinateZ;
    tensor.element11 += normalSpinWeight * coordinateY * coordinateY;
    tensor.element12 += normalSpinWeight * coordinateY * coordinateZ;
    tensor.element22 += normalSpinWeight * coordinateZ * coordinateZ;
}

// Multiplies a symmetric 3x3 tensor by a 3D vector: result = tensor * vector.
[[nodiscard]] inline math::Vector3Double multiplySymmetricTensor3x3(const SymmetricTensor3x3& tensor,
                                                                    const math::Vector3Double& vector) noexcept {
    return math::Vector3Double{
        tensor.element00 * vector.coordinateX + tensor.element01 * vector.coordinateY +
            tensor.element02 * vector.coordinateZ,
        tensor.element01 * vector.coordinateX + tensor.element11 * vector.coordinateY +
            tensor.element12 * vector.coordinateZ,
        tensor.element02 * vector.coordinateX + tensor.element12 * vector.coordinateY +
            tensor.element22 * vector.coordinateZ,
    };
}

// Solves symmetric positive-definite 3x3 linear system M * omega = rightHandSide with scale normalization so
// large planetary torque tensors (~1e44 N*m*s) never overflow or underflow the 3x3 determinant.
[[nodiscard]] inline math::Vector3Double solveSymmetricPositiveDefinite3x3(
    const SymmetricTensor3x3& tensor, const math::Vector3Double& rightHandSide) noexcept {
    const double maximumMagnitude =
        std::max({std::abs(tensor.element00), std::abs(tensor.element01), std::abs(tensor.element02),
                  std::abs(tensor.element11), std::abs(tensor.element12), std::abs(tensor.element22)});
    if (!std::isfinite(maximumMagnitude) || maximumMagnitude <= 0.0) {
        return math::Vector3Double{0.0, 0.0, 0.0};
    }

    const double inverseScale = 1.0 / maximumMagnitude;
    const double entry00 = tensor.element00 * inverseScale;
    const double entry01 = tensor.element01 * inverseScale;
    const double entry02 = tensor.element02 * inverseScale;
    const double entry11 = tensor.element11 * inverseScale;
    const double entry12 = tensor.element12 * inverseScale;
    const double entry22 = tensor.element22 * inverseScale;

    const double cofactor00 = entry11 * entry22 - entry12 * entry12;
    const double cofactor01 = entry02 * entry12 - entry01 * entry22;
    const double cofactor02 = entry01 * entry12 - entry02 * entry11;
    const double cofactor11 = entry00 * entry22 - entry02 * entry02;
    const double cofactor12 = entry01 * entry02 - entry00 * entry12;
    const double cofactor22 = entry00 * entry11 - entry01 * entry01;

    const double determinant = entry00 * cofactor00 + entry01 * cofactor01 + entry02 * cofactor02;
    if (!std::isfinite(determinant) || std::abs(determinant) <= 1.0e-18) {
        return math::Vector3Double{0.0, 0.0, 0.0};
    }

    const double scaledRightHandX = rightHandSide.coordinateX * inverseScale;
    const double scaledRightHandY = rightHandSide.coordinateY * inverseScale;
    const double scaledRightHandZ = rightHandSide.coordinateZ * inverseScale;
    const double inverseDeterminant = 1.0 / determinant;

    return math::Vector3Double{
        (cofactor00 * scaledRightHandX + cofactor01 * scaledRightHandY + cofactor02 * scaledRightHandZ) *
            inverseDeterminant,
        (cofactor01 * scaledRightHandX + cofactor11 * scaledRightHandY + cofactor12 * scaledRightHandZ) *
            inverseDeterminant,
        (cofactor02 * scaledRightHandX + cofactor12 * scaledRightHandY + cofactor22 * scaledRightHandZ) *
            inverseDeterminant,
    };
}

} // namespace derivean::simulation::tectonicPlates
