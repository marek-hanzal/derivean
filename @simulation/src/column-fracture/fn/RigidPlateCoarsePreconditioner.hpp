// Cohesive algebraic rigid-plate 3-DOF Euler-pole coarse subspace preconditioner (~740 lines) for spherical
// thin-viscous-sheet and membrane PCG solvers (Nicolaides 1987; Vanek, Mandel & Brezina 1996; Stadler et al. 2010):
// partitions intact tectonic plates and stiff cratonic blocks into connected rigid-body aggregates, assembles the exact
// Galerkin coarse operator A_c = Z^T A Z in O(N + E_boundary), solves A_c via dense Cholesky with cached L^T & inverse
// diagonal for stride-1 zero-division SIMD back-substitution, and applies the strictly SPD two-level additive
// correction Z A_c^-1 Z^T with bitwise 1T == NT determinism.
#pragma once

#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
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
    std::vector<std::int32_t> cellPlateIndices;  // -1 for unaggregated sliver cells, else [0, plateCount)
    std::vector<double> choleskyLowerFactor;     // (3 * plateCount) x (3 * plateCount) row-major lower triangular L
    std::vector<double> choleskyUpperTranspose;  // (3 * plateCount) x (3 * plateCount) row-major L^T for stride-1 solve
    std::vector<double> choleskyInverseDiagonal; // size = 3 * plateCount (1 / L[r][r], eliminates inner divisions)
    std::vector<double> chunkPlateTorqueBuffer;  // chunkCount * (3 * plateCount) deterministic reduction buffer
    std::vector<double> coarseRightHandSide;     // size = 3 * plateCount
    std::vector<double> coarseReductionCompensation; // size = 3 * plateCount (Neumaier error term for stride-1 sum)
    std::vector<double> coarseEulerVector;           // size = 3 * plateCount (R * omega_p in m/s)

    // Reusable build scratch buffers (overwritten completely on every buildRigidPlateCoarseSpace call).
    std::vector<double> scratchCellMaximumSpring;
    std::vector<std::uint8_t> scratchEdgeIsStrong;
    std::vector<std::int32_t> scratchRawComponent;
    std::vector<std::uint32_t> scratchBreadthFirstQueue;
    std::vector<std::uint32_t> scratchComponentSizes;
    std::vector<std::int32_t> scratchRawToSelectedPlate;
    std::vector<std::vector<std::uint32_t>> scratchComponentCellLists;
    std::vector<std::uint32_t> scratchQualifyingComponents;
    std::vector<double> scratchChunkBasalBlocks;
    std::vector<double> scratchChunkGalerkinMatrices;

    void reset() noexcept {
        isValid = false;
        plateCount = 0U;
    }
};

namespace detail {

inline void addOuterProductToMatrixBlock(double* matrixData, std::size_t dimension, std::size_t rowOffset,
                                         std::size_t columnOffset, const core::Vector3Double& rowVector,
                                         const core::Vector3Double& columnVector, double scale) noexcept {
    const double rowValues[3] = {rowVector.coordinateX, rowVector.coordinateY, rowVector.coordinateZ};
    const double columnValues[3] = {columnVector.coordinateX, columnVector.coordinateY, columnVector.coordinateZ};
    for (std::size_t row = 0U; row < 3U; ++row) {
        const double scaledRow = scale * rowValues[row];
        double* destinationRow = matrixData + (rowOffset + row) * dimension + columnOffset;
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

inline void solveCholeskyInPlace(std::span<const double> choleskyLowerFactor,
                                 std::span<const double> choleskyUpperTranspose,
                                 std::span<const double> choleskyInverseDiagonal, std::size_t dimension,
                                 std::span<const double> rightHandSide, std::span<double> solution) noexcept {
    const double* lowerPointer = choleskyLowerFactor.data();
    const double* upperPointer = choleskyUpperTranspose.data();
    const double* inverseDiagonalPointer = choleskyInverseDiagonal.data();
    const double* rightHandSidePointer = rightHandSide.data();
    double* solutionPointer = solution.data();

    for (std::size_t row = 0U; row < dimension; ++row) {
        double sum = rightHandSidePointer[row];
        const double* factorRow = lowerPointer + row * dimension;
        for (std::size_t column = 0U; column < row; ++column) {
            sum -= factorRow[column] * solutionPointer[column];
        }
        solutionPointer[row] = sum * inverseDiagonalPointer[row];
    }
    for (std::size_t reverseRow = dimension; reverseRow > 0U; --reverseRow) {
        const std::size_t row = reverseRow - 1U;
        double sum = solutionPointer[row];
        const double* transposeRow = upperPointer + row * dimension;
        for (std::size_t column = row + 1U; column < dimension; ++column) {
            sum -= transposeRow[column] * solutionPointer[column];
        }
        solutionPointer[row] = sum * inverseDiagonalPointer[row];
    }
}

} // namespace detail

// Deterministically partitions intact tectonic plates & stiff cratonic blocks into <= plateCountCap coarse rigid-body
// aggregates and builds the exact Galerkin coarse matrix A_c = Z^T A Z (with Cholesky factor) for two-level PCG.
inline void buildRigidPlateCoarseSpace(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                       std::span<const double> cellBasalStiffnessNewtonsPerMeter,
                                       std::span<const double> edgeSpringStiffnessNewtonsPerMeter,
                                       std::span<const double> edgeDamage, RigidPlateCoarseSpace& coarseSpace,
                                       std::size_t chunkCount, bool bisectOversizedPlates = true,
                                       std::uint32_t plateCountCap = RigidPlateCoarseSpace::maximumCoarsePlateCount,
                                       core::WorkQueue* workQueue = nullptr, bool skipWhenSinglePlate = false,
                                       std::span<const std::uint32_t> compactNeighborIndices = {},
                                       std::span<const std::array<std::uint32_t, 2U>> compactEdgeCellPairs = {}) {
    coarseSpace.reset();
    const std::uint32_t cellCount = grid.totalCellCount;
    const std::size_t edgeCount = grid.edges.size();
    if (cellCount < RigidPlateCoarseSpace::minimumCellsPerCoarsePlate ||
        edgeSpringStiffnessNewtonsPerMeter.size() != edgeCount) {
        return;
    }

    const std::size_t parallelCellChunkSize =
        (cellCount >= 16384U) ? 2048U : planetColumns::deterministicColumnChunkSize;
    const std::size_t parallelEdgeChunkSize = (edgeCount >= 65536U) ? 8192U : planetColumns::deterministicEdgeChunkSize;

    // 1. Identify strong intra-plate connections in parallel (zero-scatter cell-gather for per-cell max spring).
    auto& cellMaximumSpring = coarseSpace.scratchCellMaximumSpring;
    cellMaximumSpring.resize(cellCount);
    double* cellMaximumSpringData = cellMaximumSpring.data();
    const double* edgeSpringData = edgeSpringStiffnessNewtonsPerMeter.data();
    const auto* neighborCounts = grid.cellPolygonVertexCounts.data();
    const auto* incidentEdges = grid.cellIncidentEdgeIndices.data();
    planetColumns::dispatchDeterministicChunks(
        cellCount, parallelCellChunkSize, workQueue,
        [&](std::size_t, std::size_t beginCell, std::size_t endCell) noexcept {
            for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                double maximumSpring = 0.0;
                const std::uint8_t neighborCount = neighborCounts[cellIndex];
                const auto& cellEdges = incidentEdges[cellIndex];
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    maximumSpring = std::max(maximumSpring, edgeSpringData[cellEdges[slot]]);
                }
                cellMaximumSpringData[cellIndex] = maximumSpring;
            }
        });

    const bool hasDamage = (edgeDamage.size() == edgeCount);
    const bool hasCompactPairs = (compactEdgeCellPairs.size() == edgeCount);
    const bool hasCompactNeighbors = (compactNeighborIndices.size() == static_cast<std::size_t>(cellCount) * 6U);
    auto& edgeIsStrong = coarseSpace.scratchEdgeIsStrong;
    edgeIsStrong.resize(edgeCount);
    std::uint8_t* edgeIsStrongData = edgeIsStrong.data();
    const double* edgeDamageData = hasDamage ? edgeDamage.data() : nullptr;
    const auto* edgesData = grid.edges.data();
    const auto* compactPairsData = hasCompactPairs ? compactEdgeCellPairs.data() : nullptr;
    const std::uint32_t* compactNeighborsData = hasCompactNeighbors ? compactNeighborIndices.data() : nullptr;
    planetColumns::dispatchDeterministicChunks(
        edgeCount, parallelEdgeChunkSize, workQueue,
        [&](std::size_t, std::size_t beginEdge, std::size_t endEdge) noexcept {
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                std::uint8_t strong = 0U;
                const double stiffness = edgeSpringData[edgeIndex];
                if (stiffness > 0.0 && (!hasDamage || edgeDamageData[edgeIndex] < 0.35)) {
                    const std::uint32_t firstCell =
                        hasCompactPairs ? compactPairsData[edgeIndex][0U] : edgesData[edgeIndex].firstCellIndex;
                    const std::uint32_t secondCell =
                        hasCompactPairs ? compactPairsData[edgeIndex][1U] : edgesData[edgeIndex].secondCellIndex;
                    const double referenceSpring =
                        std::max(cellMaximumSpringData[firstCell], cellMaximumSpringData[secondCell]);
                    if (referenceSpring > 0.0 && stiffness >= 0.40 * referenceSpring) {
                        strong = 1U;
                    }
                }
                edgeIsStrongData[edgeIndex] = strong;
            }
        });

    // 2. Deterministic BFS connected components in ascending cell index order. Discard < minimumCellsPerCoarsePlate
    //    disconnected sliver islands BEFORE bisection so tiny fault slivers never saturate maximumCoarsePlateCount.
    //    When !bisectOversizedPlates (hybrid MG+RP path), skip per-component vector copies completely.
    auto& rawComponent = coarseSpace.scratchRawComponent;
    rawComponent.assign(cellCount, -1);
    auto& breadthFirstQueue = coarseSpace.scratchBreadthFirstQueue;
    breadthFirstQueue.reserve(cellCount);
    auto& componentSizes = coarseSpace.scratchComponentSizes;
    componentSizes.clear();
    auto& componentCellLists = coarseSpace.scratchComponentCellLists;
    if (bisectOversizedPlates) {
        componentCellLists.clear();
    }

    std::int32_t nextComponentIdentifier = 0;
    for (std::uint32_t seedCell = 0U; seedCell < cellCount; ++seedCell) {
        if (rawComponent[seedCell] >= 0) {
            continue;
        }
        const std::int32_t componentIdentifier = nextComponentIdentifier++;
        rawComponent[seedCell] = componentIdentifier;
        breadthFirstQueue.clear();
        breadthFirstQueue.push_back(seedCell);
        std::size_t queueHead = 0U;
        while (queueHead < breadthFirstQueue.size()) {
            const std::uint32_t current = breadthFirstQueue[queueHead++];
            const std::uint8_t neighborCount = neighborCounts[current];
            const auto& cellEdges = incidentEdges[current];
            const std::size_t neighborBase = static_cast<std::size_t>(current) * 6U;
            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                const std::uint32_t edgeIndex = cellEdges[slot];
                if (edgeIsStrongData[edgeIndex] == 0U) {
                    continue;
                }
                const std::uint32_t neighbor = hasCompactNeighbors ? compactNeighborsData[neighborBase + slot]
                                                                   : ((edgesData[edgeIndex].firstCellIndex == current)
                                                                          ? edgesData[edgeIndex].secondCellIndex
                                                                          : edgesData[edgeIndex].firstCellIndex);
                if (rawComponent[neighbor] < 0) {
                    rawComponent[neighbor] = componentIdentifier;
                    breadthFirstQueue.push_back(neighbor);
                }
            }
        }
        if (bisectOversizedPlates) {
            if (breadthFirstQueue.size() >= RigidPlateCoarseSpace::minimumCellsPerCoarsePlate) {
                componentCellLists.push_back(breadthFirstQueue);
            }
        } else {
            componentSizes.push_back(static_cast<std::uint32_t>(breadthFirstQueue.size()));
        }
    }

    const std::uint32_t effectivePlateCap =
        std::clamp<std::uint32_t>(plateCountCap, 1U, RigidPlateCoarseSpace::maximumCoarsePlateCount);
    std::uint32_t selectedCount = 0U;

    if (!bisectOversizedPlates) {
        auto& qualifyingComponents = coarseSpace.scratchQualifyingComponents;
        qualifyingComponents.clear();
        qualifyingComponents.reserve(componentSizes.size());
        for (std::uint32_t componentIdentifier = 0U; componentIdentifier < componentSizes.size();
             ++componentIdentifier) {
            if (componentSizes[componentIdentifier] >= RigidPlateCoarseSpace::minimumCellsPerCoarsePlate) {
                qualifyingComponents.push_back(componentIdentifier);
            }
        }
        if (qualifyingComponents.empty() || (skipWhenSinglePlate && qualifyingComponents.size() <= 1U)) {
            return;
        }
        std::stable_sort(qualifyingComponents.begin(), qualifyingComponents.end(),
                         [&](std::uint32_t firstIdentifier, std::uint32_t secondIdentifier) {
                             return componentSizes[firstIdentifier] > componentSizes[secondIdentifier];
                         });
        selectedCount =
            static_cast<std::uint32_t>(std::min<std::size_t>(qualifyingComponents.size(), effectivePlateCap));

        auto& rawToSelectedPlate = coarseSpace.scratchRawToSelectedPlate;
        rawToSelectedPlate.assign(componentSizes.size(), -1);
        for (std::uint32_t plateIndex = 0U; plateIndex < selectedCount; ++plateIndex) {
            rawToSelectedPlate[qualifyingComponents[plateIndex]] = static_cast<std::int32_t>(plateIndex);
        }
        coarseSpace.cellPlateIndices.resize(cellCount);
        std::int32_t* plateIndexDestination = coarseSpace.cellPlateIndices.data();
        const std::int32_t* rawComponentData = rawComponent.data();
        const std::int32_t* remapData = rawToSelectedPlate.data();
        planetColumns::dispatchDeterministicChunks(
            cellCount, parallelCellChunkSize, workQueue,
            [&](std::size_t, std::size_t beginCell, std::size_t endCell) noexcept {
                for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                    const std::int32_t rawComponentIndex = rawComponentData[cellIndex];
                    plateIndexDestination[cellIndex] = (rawComponentIndex >= 0) ? remapData[rawComponentIndex] : -1;
                }
            });
    } else {
        // 2b. Recursively bisect oversized connected plates along their principal spatial axis into <=
        // effectivePlateCap
        //     balanced rigid-body aggregates (Vanek, Mandel & Brezina 1996) for the non-MG L1-L4 solver path.
        const std::size_t targetMaximumAggregateCells =
            std::max<std::size_t>(RigidPlateCoarseSpace::minimumCellsPerCoarsePlate * 4U, cellCount / 40U);
        while (componentCellLists.size() < effectivePlateCap) {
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

        auto& qualifyingComponents = coarseSpace.scratchQualifyingComponents;
        qualifyingComponents.clear();
        qualifyingComponents.reserve(componentCellLists.size());
        for (std::uint32_t componentIdentifier = 0U; componentIdentifier < componentCellLists.size();
             ++componentIdentifier) {
            if (componentCellLists[componentIdentifier].size() >= RigidPlateCoarseSpace::minimumCellsPerCoarsePlate) {
                qualifyingComponents.push_back(componentIdentifier);
            }
        }
        if (qualifyingComponents.empty() || (skipWhenSinglePlate && qualifyingComponents.size() <= 1U)) {
            return;
        }
        std::stable_sort(qualifyingComponents.begin(), qualifyingComponents.end(),
                         [&](std::uint32_t firstIdentifier, std::uint32_t secondIdentifier) {
                             return componentCellLists[firstIdentifier].size() >
                                    componentCellLists[secondIdentifier].size();
                         });
        selectedCount =
            static_cast<std::uint32_t>(std::min<std::size_t>(qualifyingComponents.size(), effectivePlateCap));

        coarseSpace.cellPlateIndices.assign(cellCount, -1);
        for (std::uint32_t plateIndex = 0U; plateIndex < selectedCount; ++plateIndex) {
            for (const std::uint32_t cellIndex : componentCellLists[qualifyingComponents[plateIndex]]) {
                coarseSpace.cellPlateIndices[cellIndex] = static_cast<std::int32_t>(plateIndex);
            }
        }
    }

    // 3. Assemble exact Galerkin coarse operator A_c = Z^T A Z (basal drag + cross-plate spring coupling) using
    //    deterministic chunked parallel accumulation on L5+ (strictly 1T == NT bitwise identical).
    const std::size_t dimension = static_cast<std::size_t>(selectedCount) * 3U;
    const std::size_t matrixEntries = dimension * dimension;
    coarseSpace.choleskyLowerFactor.assign(matrixEntries, 0.0);

    const std::int32_t* plateIndexData = coarseSpace.cellPlateIndices.data();
    const double* basalStiffnessData = cellBasalStiffnessNewtonsPerMeter.data();
    const auto* directionsData = grid.cellDirections.data();
    double* lowerFactorData = coarseSpace.choleskyLowerFactor.data();

    const bool useChunkedParallelGalerkin = (cellCount >= 8192U && dimension <= 96U);
    if (useChunkedParallelGalerkin) {
        constexpr std::size_t basalChunkSize = 4096U;
        const std::size_t basalChunkCount = planetColumns::computeDeterministicChunkCount(cellCount, basalChunkSize);
        const std::size_t basalBlockDoublesPerChunk = static_cast<std::size_t>(selectedCount) * 9U;
        auto& chunkBasalBlocks = coarseSpace.scratchChunkBasalBlocks;
        chunkBasalBlocks.resize(basalChunkCount * basalBlockDoublesPerChunk);
        double* chunkBasalData = chunkBasalBlocks.data();

        planetColumns::dispatchDeterministicChunks(
            cellCount, basalChunkSize, workQueue,
            [&](std::size_t chunkIndex, std::size_t beginCell, std::size_t endCell) noexcept {
                double* localBlocks = chunkBasalData + chunkIndex * basalBlockDoublesPerChunk;
                std::fill(localBlocks, localBlocks + basalBlockDoublesPerChunk, 0.0);
                for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                    const std::int32_t plateIndex = plateIndexData[cellIndex];
                    if (plateIndex < 0) {
                        continue;
                    }
                    const double basalStiffness = basalStiffnessData[cellIndex];
                    if (!(basalStiffness > 0.0)) {
                        continue;
                    }
                    const auto& normal = directionsData[cellIndex];
                    double* block = localBlocks + static_cast<std::size_t>(plateIndex) * 9U;
                    const double normalX = normal.coordinateX;
                    const double normalY = normal.coordinateY;
                    const double normalZ = normal.coordinateZ;
                    block[0U] += basalStiffness * (1.0 - normalX * normalX);
                    block[1U] += basalStiffness * (-normalX * normalY);
                    block[2U] += basalStiffness * (-normalX * normalZ);
                    block[3U] += basalStiffness * (-normalY * normalX);
                    block[4U] += basalStiffness * (1.0 - normalY * normalY);
                    block[5U] += basalStiffness * (-normalY * normalZ);
                    block[6U] += basalStiffness * (-normalZ * normalX);
                    block[7U] += basalStiffness * (-normalZ * normalY);
                    block[8U] += basalStiffness * (1.0 - normalZ * normalZ);
                }
            });
        for (std::size_t chunkIndex = 0U; chunkIndex < basalChunkCount; ++chunkIndex) {
            const double* localBlocks = chunkBasalData + chunkIndex * basalBlockDoublesPerChunk;
            for (std::uint32_t plateIndex = 0U; plateIndex < selectedCount; ++plateIndex) {
                const double* block = localBlocks + static_cast<std::size_t>(plateIndex) * 9U;
                const std::size_t blockOffset = static_cast<std::size_t>(plateIndex) * 3U;
                for (std::size_t row = 0U; row < 3U; ++row) {
                    double* destinationRow = lowerFactorData + (blockOffset + row) * dimension + blockOffset;
                    destinationRow[0U] += block[row * 3U + 0U];
                    destinationRow[1U] += block[row * 3U + 1U];
                    destinationRow[2U] += block[row * 3U + 2U];
                }
            }
        }

        constexpr std::size_t edgeGalerkinChunkSize = 12288U;
        const std::size_t edgeGalerkinChunks =
            planetColumns::computeDeterministicChunkCount(edgeCount, edgeGalerkinChunkSize);
        auto& chunkGalerkinMatrices = coarseSpace.scratchChunkGalerkinMatrices;
        chunkGalerkinMatrices.resize(edgeGalerkinChunks * matrixEntries);
        double* chunkMatricesData = chunkGalerkinMatrices.data();

        planetColumns::dispatchDeterministicChunks(
            edgeCount, edgeGalerkinChunkSize, workQueue,
            [&](std::size_t chunkIndex, std::size_t beginEdge, std::size_t endEdge) noexcept {
                double* localMatrix = chunkMatricesData + chunkIndex * matrixEntries;
                std::fill(localMatrix, localMatrix + matrixEntries, 0.0);
                for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                    const std::uint32_t firstCell =
                        hasCompactPairs ? compactPairsData[edgeIndex][0U] : edgesData[edgeIndex].firstCellIndex;
                    const std::uint32_t secondCell =
                        hasCompactPairs ? compactPairsData[edgeIndex][1U] : edgesData[edgeIndex].secondCellIndex;
                    const std::int32_t firstPlate = plateIndexData[firstCell];
                    const std::int32_t secondPlate = plateIndexData[secondCell];
                    if (firstPlate == secondPlate) {
                        continue; // Exact Killing invariance: rigid rotation produces zero interior spring strain.
                    }
                    const double springStiffness = edgeSpringData[edgeIndex];
                    if (!(springStiffness > 0.0)) {
                        continue;
                    }
                    const auto& edge = edgesData[edgeIndex];
                    const core::Vector3Double firstTorqueAxis =
                        core::computeCrossProduct(directionsData[firstCell], edge.outwardTangentFromFirst);
                    const core::Vector3Double secondTorqueAxis =
                        core::computeCrossProduct(directionsData[secondCell], edge.outwardTangentFromSecond);
                    if (firstPlate >= 0) {
                        const std::size_t firstOffset = static_cast<std::size_t>(firstPlate) * 3U;
                        detail::addOuterProductToMatrixBlock(localMatrix, dimension, firstOffset, firstOffset,
                                                             firstTorqueAxis, firstTorqueAxis, springStiffness);
                    }
                    if (secondPlate >= 0) {
                        const std::size_t secondOffset = static_cast<std::size_t>(secondPlate) * 3U;
                        detail::addOuterProductToMatrixBlock(localMatrix, dimension, secondOffset, secondOffset,
                                                             secondTorqueAxis, secondTorqueAxis, springStiffness);
                    }
                    if (firstPlate >= 0 && secondPlate >= 0) {
                        const std::size_t firstOffset = static_cast<std::size_t>(firstPlate) * 3U;
                        const std::size_t secondOffset = static_cast<std::size_t>(secondPlate) * 3U;
                        detail::addOuterProductToMatrixBlock(localMatrix, dimension, firstOffset, secondOffset,
                                                             firstTorqueAxis, secondTorqueAxis, springStiffness);
                        detail::addOuterProductToMatrixBlock(localMatrix, dimension, secondOffset, firstOffset,
                                                             secondTorqueAxis, firstTorqueAxis, springStiffness);
                    }
                }
            });
        for (std::size_t chunkIndex = 0U; chunkIndex < edgeGalerkinChunks; ++chunkIndex) {
            const double* localMatrix = chunkMatricesData + chunkIndex * matrixEntries;
            for (std::size_t entry = 0U; entry < matrixEntries; ++entry) {
                lowerFactorData[entry] += localMatrix[entry];
            }
        }
    } else {
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const std::int32_t plateIndex = plateIndexData[cellIndex];
            if (plateIndex < 0) {
                continue;
            }
            const double basalStiffness = basalStiffnessData[cellIndex];
            if (!(basalStiffness > 0.0)) {
                continue;
            }
            const auto& normal = directionsData[cellIndex];
            const std::size_t blockOffset = static_cast<std::size_t>(plateIndex) * 3U;
            const double normalComponents[3] = {normal.coordinateX, normal.coordinateY, normal.coordinateZ};
            for (std::size_t row = 0U; row < 3U; ++row) {
                for (std::size_t column = 0U; column < 3U; ++column) {
                    const double projection =
                        (row == column ? 1.0 : 0.0) - normalComponents[row] * normalComponents[column];
                    lowerFactorData[(blockOffset + row) * dimension + (blockOffset + column)] +=
                        basalStiffness * projection;
                }
            }
        }

        for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
            const auto& edge = edgesData[edgeIndex];
            const std::int32_t firstPlate = plateIndexData[edge.firstCellIndex];
            const std::int32_t secondPlate = plateIndexData[edge.secondCellIndex];
            if (firstPlate == secondPlate) {
                continue; // Exact Killing invariance: rigid rotation produces identically zero interior spring strain.
            }
            const double springStiffness = edgeSpringData[edgeIndex];
            if (!(springStiffness > 0.0)) {
                continue;
            }
            const core::Vector3Double firstTorqueAxis =
                core::computeCrossProduct(directionsData[edge.firstCellIndex], edge.outwardTangentFromFirst);
            const core::Vector3Double secondTorqueAxis =
                core::computeCrossProduct(directionsData[edge.secondCellIndex], edge.outwardTangentFromSecond);
            if (firstPlate >= 0) {
                const std::size_t firstOffset = static_cast<std::size_t>(firstPlate) * 3U;
                detail::addOuterProductToMatrixBlock(lowerFactorData, dimension, firstOffset, firstOffset,
                                                     firstTorqueAxis, firstTorqueAxis, springStiffness);
            }
            if (secondPlate >= 0) {
                const std::size_t secondOffset = static_cast<std::size_t>(secondPlate) * 3U;
                detail::addOuterProductToMatrixBlock(lowerFactorData, dimension, secondOffset, secondOffset,
                                                     secondTorqueAxis, secondTorqueAxis, springStiffness);
            }
            if (firstPlate >= 0 && secondPlate >= 0) {
                const std::size_t firstOffset = static_cast<std::size_t>(firstPlate) * 3U;
                const std::size_t secondOffset = static_cast<std::size_t>(secondPlate) * 3U;
                detail::addOuterProductToMatrixBlock(lowerFactorData, dimension, firstOffset, secondOffset,
                                                     firstTorqueAxis, secondTorqueAxis, springStiffness);
                detail::addOuterProductToMatrixBlock(lowerFactorData, dimension, secondOffset, firstOffset,
                                                     secondTorqueAxis, firstTorqueAxis, springStiffness);
            }
        }
    }

    if (!detail::factorizeSymmetricPositiveDefiniteCholesky(coarseSpace.choleskyLowerFactor, dimension)) {
        return;
    }
    // Precompute row-major L^T and inverse diagonal once per build for stride-1 zero-division SIMD PCG solves.
    coarseSpace.choleskyUpperTranspose.assign(dimension * dimension, 0.0);
    coarseSpace.choleskyInverseDiagonal.resize(dimension);
    for (std::size_t row = 0U; row < dimension; ++row) {
        coarseSpace.choleskyInverseDiagonal[row] = 1.0 / coarseSpace.choleskyLowerFactor[row * dimension + row];
        for (std::size_t column = row; column < dimension; ++column) {
            coarseSpace.choleskyUpperTranspose[row * dimension + column] =
                coarseSpace.choleskyLowerFactor[column * dimension + row];
        }
    }
    coarseSpace.plateCount = selectedCount;
    coarseSpace.chunkPlateTorqueBuffer.assign(chunkCount * dimension, 0.0);
    coarseSpace.coarseRightHandSide.assign(dimension, 0.0);
    coarseSpace.coarseReductionCompensation.assign(dimension, 0.0);
    coarseSpace.coarseEulerVector.assign(dimension, 0.0);
    coarseSpace.isValid = true;
}

// Reduces pre-accumulated per-chunk coarse torques deterministically across thread counts in stride-1 contiguous order,
// solves y = A_c^-1 (Z^T residual) into coarseSpace.coarseEulerVector, and returns <Z^T residual, y> >= 0.
[[nodiscard]] inline double finalizeCoarseRigidPlateCorrectionFromChunks(RigidPlateCoarseSpace& coarseSpace,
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

    detail::solveCholeskyInPlace(coarseSpace.choleskyLowerFactor, coarseSpace.choleskyUpperTranspose,
                                 coarseSpace.choleskyInverseDiagonal, dimension, coarseSpace.coarseRightHandSide,
                                 coarseSpace.coarseEulerVector);

    world::CompensatedSum coarseRho{};
    for (std::size_t degreeOfFreedomIndex = 0U; degreeOfFreedomIndex < dimension; ++degreeOfFreedomIndex) {
        world::accumulate(coarseRho, coarseSpace.coarseRightHandSide[degreeOfFreedomIndex] *
                                         coarseSpace.coarseEulerVector[degreeOfFreedomIndex]);
    }
    return std::max(0.0, world::combined(coarseRho));
}

// Solves y = A_c^-1 (Z^T residual) deterministically across thread counts, stores y in coarseSpace.coarseEulerVector,
// and returns the exact coarse inner product <Z^T residual, y> >= 0 for two-level PCG rho accumulation.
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

    return finalizeCoarseRigidPlateCorrectionFromChunks(coarseSpace, chunkCount);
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
