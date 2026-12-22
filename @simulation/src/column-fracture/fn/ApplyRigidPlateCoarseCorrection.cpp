#include "column-fracture/fn/RigidPlateCoarsePreconditioner.hpp"

#include "column-fracture/fn/AssembleRigidPlateGalerkinSystem.hpp"
#include "column-fracture/fn/PartitionRigidPlateClusters.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "spherical-multigrid/fn/DenseCholeskySolver.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnFracture {

void buildRigidPlateCoarseSpace(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                std::span<const double> cellBasalStiffnessNewtonsPerMeter,
                                std::span<const double> edgeSpringStiffnessNewtonsPerMeter,
                                std::span<const double> edgeDamage, RigidPlateCoarseSpace& coarseSpace,
                                std::size_t chunkCount, bool bisectOversizedPlates, std::uint32_t plateCountCap,
                                core::WorkQueue* workQueue, bool skipWhenSinglePlate,
                                std::span<const std::uint32_t> compactNeighborIndices,
                                std::span<const std::array<std::uint32_t, 2U>> compactEdgeCellPairs) {
    coarseSpace.reset();
    const std::uint32_t cellCount = grid.totalCellCount;
    const std::size_t edgeCount = grid.edges.size();
    if (cellCount < RigidPlateCoarseSpace::minimumCellsPerCoarsePlate ||
        edgeSpringStiffnessNewtonsPerMeter.size() != edgeCount) {
        return;
    }

    const std::uint32_t selectedCount = partitionRigidPlateClusters(
        grid, edgeSpringStiffnessNewtonsPerMeter, edgeDamage, coarseSpace, bisectOversizedPlates, plateCountCap,
        workQueue, skipWhenSinglePlate, compactNeighborIndices, compactEdgeCellPairs);
    if (selectedCount == 0U) {
        return;
    }

    assembleAndFactorRigidPlateGalerkinSystem(grid, cellBasalStiffnessNewtonsPerMeter,
                                              edgeSpringStiffnessNewtonsPerMeter, coarseSpace, selectedCount,
                                              chunkCount, workQueue, compactEdgeCellPairs);
}

double finalizeCoarseRigidPlateCorrectionFromChunks(RigidPlateCoarseSpace& coarseSpace,
                                                    std::size_t chunkCount) noexcept {
    const std::size_t dimension = static_cast<std::size_t>(coarseSpace.plateCount) * 3U;
    const double* chunkBufferPointer = coarseSpace.chunkPlateTorqueBuffer.data();
    double* rightHandSidePointer = coarseSpace.coarseRightHandSide.data();
    double* compensationPointer = coarseSpace.coarseReductionCompensation.data();
    std::fill(rightHandSidePointer, rightHandSidePointer + dimension, 0.0);
    std::fill(compensationPointer, compensationPointer + dimension, 0.0);

    // Chunk-outer, DOF-inner Neumaier reduction keeps stride-1 cache access while preserving exact 1T == NT bit parity.
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        const double* chunkRow = chunkBufferPointer + chunkIndex * dimension;
        for (std::size_t degreeOfFreedomIndex = 0U; degreeOfFreedomIndex < dimension; ++degreeOfFreedomIndex) {
            const double value = chunkRow[degreeOfFreedomIndex];
            const double sum = rightHandSidePointer[degreeOfFreedomIndex];
            const double tentative = sum + value;
            if (std::abs(sum) >= std::abs(value)) {
                compensationPointer[degreeOfFreedomIndex] += (sum - tentative) + value;
            } else {
                compensationPointer[degreeOfFreedomIndex] += (value - tentative) + sum;
            }
            rightHandSidePointer[degreeOfFreedomIndex] = tentative;
        }
    }
    for (std::size_t degreeOfFreedomIndex = 0U; degreeOfFreedomIndex < dimension; ++degreeOfFreedomIndex) {
        rightHandSidePointer[degreeOfFreedomIndex] += compensationPointer[degreeOfFreedomIndex];
    }

    sphericalMultigrid::solveDenseCholesky(coarseSpace.choleskyFactor, coarseSpace.coarseRightHandSide,
                                           coarseSpace.coarseEulerVector);

    world::CompensatedSum coarseRho{};
    for (std::size_t degreeOfFreedomIndex = 0U; degreeOfFreedomIndex < dimension; ++degreeOfFreedomIndex) {
        world::accumulate(coarseRho, coarseSpace.coarseRightHandSide[degreeOfFreedomIndex] *
                                         coarseSpace.coarseEulerVector[degreeOfFreedomIndex]);
    }
    return std::max(0.0, world::combined(coarseRho));
}

double solveCoarseRigidPlateCorrection(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                       std::span<const TangentVector2D> residual, RigidPlateCoarseSpace& coarseSpace,
                                       std::size_t chunkSize, core::WorkQueue* workQueue) {
    const std::uint32_t cellCount = grid.totalCellCount;
    const std::size_t dimension = static_cast<std::size_t>(coarseSpace.plateCount) * 3U;
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    if (coarseSpace.chunkPlateTorqueBuffer.size() != chunkCount * dimension) {
        coarseSpace.chunkPlateTorqueBuffer.assign(chunkCount * dimension, 0.0);
    }

    const std::int32_t* platePointer = coarseSpace.cellPlateIndices.data();
    const TangentVector2D* residualPointer = residual.data();
    const core::Vector3Double* eastPointer = grid.cellEastTangents.data();
    const core::Vector3Double* northPointer = grid.cellNorthTangents.data();
    double* chunkBufferPointer = coarseSpace.chunkPlateTorqueBuffer.data();

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            double* localTorque = chunkBufferPointer + chunkIndex * dimension;
            std::fill(localTorque, localTorque + dimension, 0.0);
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const std::int32_t plateIndex = platePointer[cellIndex];
                if (plateIndex < 0) {
                    continue;
                }
                const auto residualVector = residualPointer[cellIndex];
                const auto& east = eastPointer[cellIndex];
                const auto& north = northPointer[cellIndex];
                const std::size_t offset = static_cast<std::size_t>(plateIndex) * 3U;
                localTorque[offset + 0U] +=
                    residualVector.east * north.coordinateX - residualVector.north * east.coordinateX;
                localTorque[offset + 1U] +=
                    residualVector.east * north.coordinateY - residualVector.north * east.coordinateY;
                localTorque[offset + 2U] +=
                    residualVector.east * north.coordinateZ - residualVector.north * east.coordinateZ;
            }
        });

    return finalizeCoarseRigidPlateCorrectionFromChunks(coarseSpace, chunkCount);
}

void addCoarseRigidPlateProlongation(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                     const RigidPlateCoarseSpace& coarseSpace, std::span<TangentVector2D> targetField,
                                     std::size_t chunkSize, core::WorkQueue* workQueue) {
    const std::uint32_t cellCount = grid.totalCellCount;
    const std::int32_t* platePointer = coarseSpace.cellPlateIndices.data();
    const double* eulerPointer = coarseSpace.coarseEulerVector.data();
    const core::Vector3Double* eastPointer = grid.cellEastTangents.data();
    const core::Vector3Double* northPointer = grid.cellNorthTangents.data();
    TangentVector2D* targetPointer = targetField.data();

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const std::int32_t plateIndex = platePointer[cellIndex];
                if (plateIndex < 0) {
                    continue;
                }
                const std::size_t offset = static_cast<std::size_t>(plateIndex) * 3U;
                const double omegaX = eulerPointer[offset + 0U];
                const double omegaY = eulerPointer[offset + 1U];
                const double omegaZ = eulerPointer[offset + 2U];
                const auto& east = eastPointer[cellIndex];
                const auto& north = northPointer[cellIndex];
                targetPointer[cellIndex].east +=
                    omegaX * north.coordinateX + omegaY * north.coordinateY + omegaZ * north.coordinateZ;
                targetPointer[cellIndex].north -=
                    omegaX * east.coordinateX + omegaY * east.coordinateY + omegaZ * east.coordinateZ;
            }
        });
}

} // namespace derivean::simulation::columnFracture
