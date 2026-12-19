#pragma once

#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <array>
#include <cmath>
#include <cstdint>
#include <span>
#include <vector>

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
                                           std::span<core::Vector3Double> tangentVectors, bool rightHandSideIsForce,
                                           core::WorkQueue* workQueue = nullptr) {
    const std::uint32_t cellCount = grid.totalCellCount;
    const std::size_t chunkCount =
        planetColumns::computeDeterministicChunkCount(cellCount, planetColumns::deterministicColumnChunkSize);
    std::vector<std::array<double, 9U>> chunkIntegrals(chunkCount, std::array<double, 9U>{});

    planetColumns::dispatchDeterministicChunks(
        cellCount, planetColumns::deterministicColumnChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            std::array<world::CompensatedSum, 9U> localSums{};
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const double weight = weights[cellIndex];
                if (!(weight > 0.0)) {
                    continue;
                }
                const auto& normal = grid.cellDirections[cellIndex];
                world::accumulate(localSums[0U], weight * (1.0 - normal.coordinateX * normal.coordinateX));
                world::accumulate(localSums[1U], -weight * normal.coordinateX * normal.coordinateY);
                world::accumulate(localSums[2U], -weight * normal.coordinateX * normal.coordinateZ);
                world::accumulate(localSums[3U], weight * (1.0 - normal.coordinateY * normal.coordinateY));
                world::accumulate(localSums[4U], -weight * normal.coordinateY * normal.coordinateZ);
                world::accumulate(localSums[5U], weight * (1.0 - normal.coordinateZ * normal.coordinateZ));

                const core::Vector3Double cross = core::computeCrossProduct(normal, tangentVectors[cellIndex]);
                const double momentScale = rightHandSideIsForce ? 1.0 : weight;
                world::accumulate(localSums[6U], momentScale * cross.coordinateX);
                world::accumulate(localSums[7U], momentScale * cross.coordinateY);
                world::accumulate(localSums[8U], momentScale * cross.coordinateZ);
            }
            for (std::size_t component = 0U; component < 9U; ++component) {
                chunkIntegrals[chunkIndex][component] = world::combined(localSums[component]);
            }
        });

    std::array<world::CompensatedSum, 9U> totalSums{};
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        for (std::size_t component = 0U; component < 9U; ++component) {
            world::accumulate(totalSums[component], chunkIntegrals[chunkIndex][component]);
        }
    }

    const std::array<double, 6U> inertiaUpperTriangle{
        world::combined(totalSums[0U]), world::combined(totalSums[1U]), world::combined(totalSums[2U]),
        world::combined(totalSums[3U]), world::combined(totalSums[4U]), world::combined(totalSums[5U]),
    };
    const core::Vector3Double angularVelocity = solveSymmetricRigidInertiaSystem(
        inertiaUpperTriangle, core::Vector3Double{world::combined(totalSums[6U]), world::combined(totalSums[7U]),
                                                  world::combined(totalSums[8U])});
    planetColumns::dispatchDeterministicChunks(
        cellCount, planetColumns::deterministicColumnChunkSize, workQueue,
        [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const auto& normal = grid.cellDirections[cellIndex];
                const core::Vector3Double rigidMotion = core::computeCrossProduct(angularVelocity, normal);
                const double subtractScale = rightHandSideIsForce ? weights[cellIndex] : 1.0;
                tangentVectors[cellIndex] =
                    core::subtractVectors(tangentVectors[cellIndex], core::scaleVector(rigidMotion, subtractScale));
            }
        });
}

} // namespace derivean::simulation::columnTectonics
