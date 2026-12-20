// Cohesive algebraic rigid-plate 3-DOF Euler-pole coarse subspace preconditioner (~460 lines) for spherical
// thin-viscous-sheet and membrane PCG solvers (Nicolaides 1987; Vanek, Mandel & Brezina 1996; Stadler et al. 2010):
// partitions intact tectonic plates and stiff cratonic blocks into connected rigid-body aggregates, assembles the exact
// Galerkin coarse operator A_c = Z^T A Z in O(N + E_boundary), solves A_c via dense Cholesky, and applies the strictly
// SPD two-level additive correction Z A_c^-1 Z^T with bitwise 1T == NT determinism.
#pragma once

#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numeric>
#include <span>
#include <vector>

namespace derivean::simulation::columnFracture {

// Interleaved 16-byte local tangent vector enabling single-cache-line 128-bit neighbor gathers (ARM64 ldp).
struct alignas(16) TangentVector2D {
    double east = 0.0;
    double north = 0.0;
};

struct RigidPlateCoarseSpace {
    static constexpr std::uint32_t maximumCoarsePlateCount = 96U;
    static constexpr std::uint32_t minimumCellsPerCoarsePlate = 6U;

    bool isValid = false;
    std::uint32_t plateCount = 0U;
    std::vector<std::int32_t> cellPlateIndices; // -1 for unaggregated sliver cells, else [0, plateCount)
    std::vector<double> choleskyLowerFactor;    // (3 * plateCount) x (3 * plateCount) row-major lower triangular
    std::vector<double> chunkPlateTorqueBuffer; // chunkCount * (3 * plateCount) deterministic reduction buffer
    std::vector<double> coarseRightHandSide;    // size = 3 * plateCount
    std::vector<double> coarseEulerVector;      // size = 3 * plateCount (R * omega_p in m/s)

    void reset() noexcept {
        isValid = false;
        plateCount = 0U;
    }
};

namespace detail {

inline void addOuterProductToMatrixBlock(std::vector<double>& matrix, std::size_t dimension, std::size_t rowOffset,
                                         std::size_t columnOffset, const core::Vector3Double& rowVector,
                                         const core::Vector3Double& columnVector, double scale) noexcept {
    const double rowValues[3] = {rowVector.coordinateX, rowVector.coordinateY, rowVector.coordinateZ};
    const double columnValues[3] = {columnVector.coordinateX, columnVector.coordinateY, columnVector.coordinateZ};
    for (std::size_t row = 0U; row < 3U; ++row) {
        const double scaledRow = scale * rowValues[row];
        double* destinationRow = matrix.data() + (rowOffset + row) * dimension + columnOffset;
        destinationRow[0U] += scaledRow * columnValues[0U];
        destinationRow[1U] += scaledRow * columnValues[1U];
        destinationRow[2U] += scaledRow * columnValues[2U];
    }
}

[[nodiscard]] inline bool factorizeSymmetricPositiveDefiniteCholesky(std::vector<double>& matrix,
                                                                     std::size_t dimension) noexcept {
    double maximumDiagonal = 0.0;
    for (std::size_t index = 0U; index < dimension; ++index) {
        maximumDiagonal = std::max(maximumDiagonal, matrix[index * dimension + index]);
    }
    if (!(maximumDiagonal > 1.0e-30)) {
        return false;
    }
    // Small Tikhonov regularization guarantees strict SPD even on near-collinear narrow sliver plates while preserving
    // exact PCG convergence to the unperturbed fine-grid operator A.
    const double diagonalFloor = 1.0e-11 * maximumDiagonal;
    for (std::size_t index = 0U; index < dimension; ++index) {
        matrix[index * dimension + index] += diagonalFloor;
    }

    for (std::size_t row = 0U; row < dimension; ++row) {
        for (std::size_t column = 0U; column <= row; ++column) {
            double sum = matrix[row * dimension + column];
            for (std::size_t inner = 0U; inner < column; ++inner) {
                sum -= matrix[row * dimension + inner] * matrix[column * dimension + inner];
            }
            if (row == column) {
                if (!(sum > 0.0) || !std::isfinite(sum)) {
                    return false;
                }
                matrix[row * dimension + row] = std::sqrt(sum);
            } else {
                matrix[row * dimension + column] = sum / matrix[column * dimension + column];
            }
        }
    }
    return true;
}

inline void solveCholeskyInPlace(std::span<const double> choleskyLowerFactor, std::size_t dimension,
                                 std::span<const double> rightHandSide, std::span<double> solution) noexcept {
    for (std::size_t row = 0U; row < dimension; ++row) {
        double sum = rightHandSide[row];
        const double* factorRow = choleskyLowerFactor.data() + row * dimension;
        for (std::size_t column = 0U; column < row; ++column) {
            sum -= factorRow[column] * solution[column];
        }
        solution[row] = sum / factorRow[row];
    }
    for (std::size_t reverseRow = dimension; reverseRow > 0U; --reverseRow) {
        const std::size_t row = reverseRow - 1U;
        double sum = solution[row];
        for (std::size_t column = row + 1U; column < dimension; ++column) {
            sum -= choleskyLowerFactor[column * dimension + row] * solution[column];
        }
        solution[row] = sum / choleskyLowerFactor[row * dimension + row];
    }
}

} // namespace detail

// Deterministically partitions intact tectonic plates & stiff cratonic blocks into <= 96 coarse rigid-body aggregates
// and builds the exact Galerkin coarse matrix A_c = Z^T A Z (with Cholesky factor) for two-level deflated PCG.
inline void buildRigidPlateCoarseSpace(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                       std::span<const double> cellBasalStiffnessNewtonsPerMeter,
                                       std::span<const double> edgeSpringStiffnessNewtonsPerMeter,
                                       std::span<const double> edgeDamage, RigidPlateCoarseSpace& coarseSpace,
                                       std::size_t chunkCount) {
    coarseSpace.reset();
    const std::uint32_t cellCount = grid.totalCellCount;
    const std::size_t edgeCount = grid.edges.size();
    if (cellCount < RigidPlateCoarseSpace::minimumCellsPerCoarsePlate ||
        edgeSpringStiffnessNewtonsPerMeter.size() != edgeCount) {
        return;
    }

    // 1. Identify strong intra-plate connections (neither damaged faults nor >2.5x passive-margin stiffness jumps).
    std::vector<double> cellMaximumSpring(cellCount, 0.0);
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const double stiffness = edgeSpringStiffnessNewtonsPerMeter[edgeIndex];
        const auto& edge = grid.edges[edgeIndex];
        cellMaximumSpring[edge.firstCellIndex] = std::max(cellMaximumSpring[edge.firstCellIndex], stiffness);
        cellMaximumSpring[edge.secondCellIndex] = std::max(cellMaximumSpring[edge.secondCellIndex], stiffness);
    }

    const bool hasDamage = (edgeDamage.size() == edgeCount);
    std::vector<std::uint8_t> edgeIsStrong(edgeCount, 0U);
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const double stiffness = edgeSpringStiffnessNewtonsPerMeter[edgeIndex];
        if (!(stiffness > 0.0)) {
            continue;
        }
        if (hasDamage && edgeDamage[edgeIndex] >= 0.35) {
            continue;
        }
        const auto& edge = grid.edges[edgeIndex];
        const double referenceSpring =
            std::max(cellMaximumSpring[edge.firstCellIndex], cellMaximumSpring[edge.secondCellIndex]);
        if (referenceSpring > 0.0 && stiffness >= 0.40 * referenceSpring) {
            edgeIsStrong[edgeIndex] = 1U;
        }
    }

    // 2. Deterministic BFS connected components in ascending cell index order.
    std::vector<std::int32_t> rawComponent(cellCount, -1);
    std::vector<std::vector<std::uint32_t>> componentCellLists;
    std::vector<std::uint32_t> breadthFirstQueue;
    breadthFirstQueue.reserve(cellCount);
    for (std::uint32_t seedCell = 0U; seedCell < cellCount; ++seedCell) {
        if (rawComponent[seedCell] >= 0) {
            continue;
        }
        const std::int32_t componentIdentifier = static_cast<std::int32_t>(componentCellLists.size());
        rawComponent[seedCell] = componentIdentifier;
        breadthFirstQueue.clear();
        breadthFirstQueue.push_back(seedCell);
        std::size_t queueHead = 0U;
        while (queueHead < breadthFirstQueue.size()) {
            const std::uint32_t current = breadthFirstQueue[queueHead++];
            const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[current];
            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[current][slot];
                if (edgeIsStrong[edgeIndex] == 0U) {
                    continue;
                }
                const auto& edge = grid.edges[edgeIndex];
                const std::uint32_t neighbor =
                    (edge.firstCellIndex == current) ? edge.secondCellIndex : edge.firstCellIndex;
                if (rawComponent[neighbor] < 0) {
                    rawComponent[neighbor] = componentIdentifier;
                    breadthFirstQueue.push_back(neighbor);
                }
            }
        }
        componentCellLists.push_back(breadthFirstQueue);
    }

    // 2b. Recursively bisect oversized connected plates along their principal spatial axis into <= 96 balanced
    //     rigid-body aggregates (Vanek, Mandel & Brezina 1996 rigid-body AMG coarse space) so both open cracks and
    //     long-wavelength intra-plate bending modes are captured directly in the exact Cholesky coarse solve.
    const std::size_t targetMaximumAggregateCells =
        std::max<std::size_t>(RigidPlateCoarseSpace::minimumCellsPerCoarsePlate * 4U, cellCount / 40U);
    while (componentCellLists.size() < RigidPlateCoarseSpace::maximumCoarsePlateCount) {
        std::size_t largestIndex = componentCellLists.size();
        std::size_t largestSize = targetMaximumAggregateCells;
        for (std::size_t componentIndex = 0U; componentIndex < componentCellLists.size(); ++componentIndex) {
            if (componentCellLists[componentIndex].size() > largestSize) {
                largestSize = componentCellLists[componentIndex].size();
                largestIndex = componentIndex;
            }
        }
        if (largestIndex >= componentCellLists.size()) {
            break;
        }
        const auto& parentCells = componentCellLists[largestIndex];
        core::Vector3Double meanDirection{};
        for (const std::uint32_t cellIndex : parentCells) {
            meanDirection = core::addVectors(meanDirection, grid.cellDirections[cellIndex]);
        }
        const double inverseParentCount = 1.0 / static_cast<double>(parentCells.size());
        meanDirection = core::scaleVector(meanDirection, inverseParentCount);

        double covariance[3][3] = {};
        for (const std::uint32_t cellIndex : parentCells) {
            const auto offset = core::subtractVectors(grid.cellDirections[cellIndex], meanDirection);
            const double values[3] = {offset.coordinateX, offset.coordinateY, offset.coordinateZ};
            for (std::size_t row = 0U; row < 3U; ++row) {
                for (std::size_t column = 0U; column < 3U; ++column) {
                    covariance[row][column] += values[row] * values[column];
                }
            }
        }
        core::Vector3Double splitAxis = core::normalizeVector(core::Vector3Double{1.0, 0.371390676, 0.731058578});
        for (std::uint32_t powerIteration = 0U; powerIteration < 8U; ++powerIteration) {
            const core::Vector3Double nextAxis{
                covariance[0][0] * splitAxis.coordinateX + covariance[0][1] * splitAxis.coordinateY +
                    covariance[0][2] * splitAxis.coordinateZ,
                covariance[1][0] * splitAxis.coordinateX + covariance[1][1] * splitAxis.coordinateY +
                    covariance[1][2] * splitAxis.coordinateZ,
                covariance[2][0] * splitAxis.coordinateX + covariance[2][1] * splitAxis.coordinateY +
                    covariance[2][2] * splitAxis.coordinateZ,
            };
            const double axisLength = core::computeVectorLength(nextAxis);
            if (!(axisLength > 1.0e-18)) {
                break;
            }
            splitAxis = core::scaleVector(nextAxis, 1.0 / axisLength);
        }

        std::vector<std::uint32_t> leftCells;
        std::vector<std::uint32_t> rightCells;
        leftCells.reserve(parentCells.size() / 2U + 1U);
        rightCells.reserve(parentCells.size() / 2U + 1U);
        for (const std::uint32_t cellIndex : parentCells) {
            const double projection = core::computeDotProduct(
                core::subtractVectors(grid.cellDirections[cellIndex], meanDirection), splitAxis);
            if (projection < 0.0) {
                leftCells.push_back(cellIndex);
            } else {
                rightCells.push_back(cellIndex);
            }
        }
        if (leftCells.size() < RigidPlateCoarseSpace::minimumCellsPerCoarsePlate ||
            rightCells.size() < RigidPlateCoarseSpace::minimumCellsPerCoarsePlate) {
            break;
        }
        componentCellLists[largestIndex] = std::move(leftCells);
        componentCellLists.push_back(std::move(rightCells));
    }

    std::vector<std::uint32_t> qualifyingComponents;
    qualifyingComponents.reserve(componentCellLists.size());
    for (std::uint32_t componentIdentifier = 0U; componentIdentifier < componentCellLists.size();
         ++componentIdentifier) {
        if (componentCellLists[componentIdentifier].size() >= RigidPlateCoarseSpace::minimumCellsPerCoarsePlate) {
            qualifyingComponents.push_back(componentIdentifier);
        }
    }
    if (qualifyingComponents.empty()) {
        return;
    }
    std::stable_sort(qualifyingComponents.begin(), qualifyingComponents.end(),
                     [&](std::uint32_t firstIdentifier, std::uint32_t secondIdentifier) {
                         return componentCellLists[firstIdentifier].size() >
                                componentCellLists[secondIdentifier].size();
                     });
    const std::uint32_t selectedCount = static_cast<std::uint32_t>(
        std::min<std::size_t>(qualifyingComponents.size(), RigidPlateCoarseSpace::maximumCoarsePlateCount));

    coarseSpace.cellPlateIndices.assign(cellCount, -1);
    for (std::uint32_t plateIndex = 0U; plateIndex < selectedCount; ++plateIndex) {
        for (const std::uint32_t cellIndex : componentCellLists[qualifyingComponents[plateIndex]]) {
            coarseSpace.cellPlateIndices[cellIndex] = static_cast<std::int32_t>(plateIndex);
        }
    }

    // 3. Assemble exact Galerkin coarse operator A_c = Z^T A Z (basal drag + cross-plate spring coupling).
    const std::size_t dimension = static_cast<std::size_t>(selectedCount) * 3U;
    coarseSpace.choleskyLowerFactor.assign(dimension * dimension, 0.0);

    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const std::int32_t plateIndex = coarseSpace.cellPlateIndices[cellIndex];
        if (plateIndex < 0) {
            continue;
        }
        const double basalStiffness = cellBasalStiffnessNewtonsPerMeter[cellIndex];
        if (!(basalStiffness > 0.0)) {
            continue;
        }
        const auto& normal = grid.cellDirections[cellIndex];
        const std::size_t blockOffset = static_cast<std::size_t>(plateIndex) * 3U;
        const double normalComponents[3] = {normal.coordinateX, normal.coordinateY, normal.coordinateZ};
        for (std::size_t row = 0U; row < 3U; ++row) {
            for (std::size_t column = 0U; column < 3U; ++column) {
                const double projection =
                    (row == column ? 1.0 : 0.0) - normalComponents[row] * normalComponents[column];
                coarseSpace.choleskyLowerFactor[(blockOffset + row) * dimension + (blockOffset + column)] +=
                    basalStiffness * projection;
            }
        }
    }

    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = grid.edges[edgeIndex];
        const std::int32_t firstPlate = coarseSpace.cellPlateIndices[edge.firstCellIndex];
        const std::int32_t secondPlate = coarseSpace.cellPlateIndices[edge.secondCellIndex];
        if (firstPlate == secondPlate) {
            continue; // Exact Killing invariance: rigid rotation produces identically zero interior spring strain.
        }
        const double springStiffness = edgeSpringStiffnessNewtonsPerMeter[edgeIndex];
        if (!(springStiffness > 0.0)) {
            continue;
        }
        const core::Vector3Double firstTorqueAxis =
            core::computeCrossProduct(grid.cellDirections[edge.firstCellIndex], edge.outwardTangentFromFirst);
        const core::Vector3Double secondTorqueAxis =
            core::computeCrossProduct(grid.cellDirections[edge.secondCellIndex], edge.outwardTangentFromSecond);
        if (firstPlate >= 0) {
            const std::size_t firstOffset = static_cast<std::size_t>(firstPlate) * 3U;
            detail::addOuterProductToMatrixBlock(coarseSpace.choleskyLowerFactor, dimension, firstOffset, firstOffset,
                                                 firstTorqueAxis, firstTorqueAxis, springStiffness);
        }
        if (secondPlate >= 0) {
            const std::size_t secondOffset = static_cast<std::size_t>(secondPlate) * 3U;
            detail::addOuterProductToMatrixBlock(coarseSpace.choleskyLowerFactor, dimension, secondOffset, secondOffset,
                                                 secondTorqueAxis, secondTorqueAxis, springStiffness);
        }
        if (firstPlate >= 0 && secondPlate >= 0) {
            const std::size_t firstOffset = static_cast<std::size_t>(firstPlate) * 3U;
            const std::size_t secondOffset = static_cast<std::size_t>(secondPlate) * 3U;
            detail::addOuterProductToMatrixBlock(coarseSpace.choleskyLowerFactor, dimension, firstOffset, secondOffset,
                                                 firstTorqueAxis, secondTorqueAxis, springStiffness);
            detail::addOuterProductToMatrixBlock(coarseSpace.choleskyLowerFactor, dimension, secondOffset, firstOffset,
                                                 secondTorqueAxis, firstTorqueAxis, springStiffness);
        }
    }

    if (!detail::factorizeSymmetricPositiveDefiniteCholesky(coarseSpace.choleskyLowerFactor, dimension)) {
        return;
    }
    coarseSpace.plateCount = selectedCount;
    coarseSpace.chunkPlateTorqueBuffer.assign(chunkCount * dimension, 0.0);
    coarseSpace.coarseRightHandSide.assign(dimension, 0.0);
    coarseSpace.coarseEulerVector.assign(dimension, 0.0);
    coarseSpace.isValid = true;
}

// Solves y = A_c^-1 (Z^T residual) deterministically across thread counts, stores y in coarseSpace.coarseEulerVector,
// and returns the exact coarse inner product <Z^T residual, y> >= 0 for fused two-level PCG rho accumulation.
[[nodiscard]] inline double solveCoarseRigidPlateCorrection(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                            std::span<const TangentVector2D> residual,
                                                            RigidPlateCoarseSpace& coarseSpace, std::size_t chunkSize,
                                                            core::WorkQueue* workQueue) {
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

    for (std::size_t degreeOfFreedomIndex = 0U; degreeOfFreedomIndex < dimension; ++degreeOfFreedomIndex) {
        world::CompensatedSum sum{};
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            world::accumulate(sum, chunkBufferPointer[chunkIndex * dimension + degreeOfFreedomIndex]);
        }
        coarseSpace.coarseRightHandSide[degreeOfFreedomIndex] = world::combined(sum);
    }

    detail::solveCholeskyInPlace(coarseSpace.choleskyLowerFactor, dimension, coarseSpace.coarseRightHandSide,
                                 coarseSpace.coarseEulerVector);

    world::CompensatedSum coarseRho{};
    for (std::size_t degreeOfFreedomIndex = 0U; degreeOfFreedomIndex < dimension; ++degreeOfFreedomIndex) {
        world::accumulate(coarseRho, coarseSpace.coarseRightHandSide[degreeOfFreedomIndex] *
                                         coarseSpace.coarseEulerVector[degreeOfFreedomIndex]);
    }
    return std::max(0.0, world::combined(coarseRho));
}

// Adds the coarse rigid-body field Z * y onto targetField (east += y.north, north -= y.east) in deterministic chunks.
inline void addCoarseRigidPlateProlongation(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                            const RigidPlateCoarseSpace& coarseSpace,
                                            std::span<TangentVector2D> targetField, std::size_t chunkSize,
                                            core::WorkQueue* workQueue) {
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
