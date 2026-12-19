#pragma once

#include "matter/fn/MaterialTotals.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <array>
#include <cmath>
#include <cstdint>
#include <span>

namespace derivean::simulation::columnTectonics {

// Solves the symmetric positive-definite 3x3 rigid-body inertia system M * omega = rightHandSide using exact cofactor
// inversion (condition number ~1.0 on S^2, bitwise deterministic).
[[nodiscard]] inline core::Vector3Double solveSymmetricRigidInertiaSystem(
    const std::array<double, 6U>& inertiaUpperTriangle, const core::Vector3Double& rightHandSide) noexcept {
    const double elementXX = inertiaUpperTriangle[0U];
    const double elementXY = inertiaUpperTriangle[1U];
    const double elementXZ = inertiaUpperTriangle[2U];
    const double elementYY = inertiaUpperTriangle[3U];
    const double elementYZ = inertiaUpperTriangle[4U];
    const double elementZZ = inertiaUpperTriangle[5U];

    const double cofactorXX = elementYY * elementZZ - elementYZ * elementYZ;
    const double cofactorXY = elementXZ * elementYZ - elementXY * elementZZ;
    const double cofactorXZ = elementXY * elementYZ - elementXZ * elementYY;
    const double cofactorYY = elementXX * elementZZ - elementXZ * elementXZ;
    const double cofactorYZ = elementXY * elementXZ - elementXX * elementYZ;
    const double cofactorZZ = elementXX * elementYY - elementXY * elementXY;

    const double determinant = elementXX * cofactorXX + elementXY * cofactorXY + elementXZ * cofactorXZ;
    if (!(std::abs(determinant) > 1.0e-30) || !std::isfinite(determinant)) {
        return core::Vector3Double{};
    }
    const double inverseDeterminant = 1.0 / determinant;
    return core::Vector3Double{
        (cofactorXX * rightHandSide.coordinateX + cofactorXY * rightHandSide.coordinateY +
         cofactorXZ * rightHandSide.coordinateZ) *
            inverseDeterminant,
        (cofactorXY * rightHandSide.coordinateX + cofactorYY * rightHandSide.coordinateY +
         cofactorYZ * rightHandSide.coordinateZ) *
            inverseDeterminant,
        (cofactorXZ * rightHandSide.coordinateX + cofactorYZ * rightHandSide.coordinateY +
         cofactorZZ * rightHandSide.coordinateZ) *
            inverseDeterminant,
    };
}

// Removes net global rigid-body angular rotation or net driving torque on S^2 (Argus & Gordon 1991 NNR frame;
// Ricard, Doglioni & Sabadini 1991 angular-momentum balance between lithosphere and mantle):
// - When rightHandSideIsForce == true, removes c_i * (omega x n_i) so sum_i (n_i x f_i) == 0.
// - When rightHandSideIsForce == false, removes (omega x n_i) so sum_i w_i * (n_i x v_i) == 0.
// Because omega x n_i is an exact Killing field on S^2, every edge strain rate, divergence, convergence, and relative
// plate velocity is preserved to machine precision while eliminating spurious planetary super-rotation.
inline void removeNetRigidRotationOnSphere(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                           std::span<const double> weights,
                                           std::span<core::Vector3Double> tangentVectors,
                                           bool rightHandSideIsForce) noexcept {
    const std::uint32_t cellCount = grid.totalCellCount;
    world::CompensatedSum inertiaXX{};
    world::CompensatedSum inertiaXY{};
    world::CompensatedSum inertiaXZ{};
    world::CompensatedSum inertiaYY{};
    world::CompensatedSum inertiaYZ{};
    world::CompensatedSum inertiaZZ{};
    world::CompensatedSum momentX{};
    world::CompensatedSum momentY{};
    world::CompensatedSum momentZ{};

    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double weight = weights[cellIndex];
        if (!(weight > 0.0)) {
            continue;
        }
        const auto& normal = grid.cellDirections[cellIndex];
        world::accumulate(inertiaXX, weight * (1.0 - normal.coordinateX * normal.coordinateX));
        world::accumulate(inertiaXY, -weight * normal.coordinateX * normal.coordinateY);
        world::accumulate(inertiaXZ, -weight * normal.coordinateX * normal.coordinateZ);
        world::accumulate(inertiaYY, weight * (1.0 - normal.coordinateY * normal.coordinateY));
        world::accumulate(inertiaYZ, -weight * normal.coordinateY * normal.coordinateZ);
        world::accumulate(inertiaZZ, weight * (1.0 - normal.coordinateZ * normal.coordinateZ));

        const core::Vector3Double cross = core::computeCrossProduct(normal, tangentVectors[cellIndex]);
        const double momentScale = rightHandSideIsForce ? 1.0 : weight;
        world::accumulate(momentX, momentScale * cross.coordinateX);
        world::accumulate(momentY, momentScale * cross.coordinateY);
        world::accumulate(momentZ, momentScale * cross.coordinateZ);
    }

    const std::array<double, 6U> inertiaUpperTriangle{
        world::combined(inertiaXX), world::combined(inertiaXY), world::combined(inertiaXZ),
        world::combined(inertiaYY), world::combined(inertiaYZ), world::combined(inertiaZZ),
    };
    const core::Vector3Double angularVelocity = solveSymmetricRigidInertiaSystem(
        inertiaUpperTriangle,
        core::Vector3Double{world::combined(momentX), world::combined(momentY), world::combined(momentZ)});
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& normal = grid.cellDirections[cellIndex];
        const core::Vector3Double rigidMotion = core::computeCrossProduct(angularVelocity, normal);
        const double subtractScale = rightHandSideIsForce ? weights[cellIndex] : 1.0;
        tangentVectors[cellIndex] =
            core::subtractVectors(tangentVectors[cellIndex], core::scaleVector(rigidMotion, subtractScale));
    }
}

} // namespace derivean::simulation::columnTectonics
