#pragma once

#include "column-fracture/schema/CompactMembraneGeometry.hpp"
#include "column-fracture/schema/RigidPlateMultigridHierarchy.hpp"
#include "column-fracture/schema/RigidPlateMultigridLevel.hpp"
#include "column-fracture/schema/RigidPlateMultigridWorkspace.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::columnFracture::detail {

// Aggregate-count threshold switching from single-chunk serial Block-3x3 Gauss-Seidel (L1..L4 coarse levels) to
// deterministic chunk-local parallel symmetric Block-3x3 Gauss-Seidel (L5/L6 first level). Strictly dependent on
// aggregateCount (never on workQueue) for exact 1T == NT bitwise parity.
inline constexpr std::uint32_t rigidPlateParallelAggregateThreshold = 1024U;
// WorkQueue dispatch thresholds for coarse 3-DOF levels (all coarse kernels write disjoint ranges, preserving exact
// 1T == NT parity): first-level assembly/restriction/post-smooth touch all fine cells or 33k+ blocks so stay parallel
// at >= 1,024 aggregates, while tiny coarse-level SpMV and prolongation stay serial on <= 8,192 / <= 16,384 levels.
inline constexpr std::uint32_t rigidPlateParallelDispatchAggregateThreshold = 8192U;
inline constexpr std::uint32_t rigidPlateFirstLevelAssemblyThreshold = 1024U;
inline constexpr std::uint32_t rigidPlateCoarseRestrictParallelParentThreshold = 256U;
inline constexpr std::uint32_t rigidPlateParallelProlongationThreshold = 16384U;
inline constexpr std::uint32_t rigidPlateParallelAggregateChunkSize = 256U;
inline constexpr std::uint32_t rigidPlateCoarseRestrictParallelChunkSize = 64U;
inline constexpr double rigidPlateStrongConnectionThreshold = 0.20;
inline constexpr double rigidPlateCoarseStrongConnectionThreshold = 0.05;
inline constexpr std::uint32_t rigidPlateCoarsestDirectAggregateLimit = 36U;
inline constexpr std::size_t rigidPlateCoarsestDirectDimensionLimit = 384U;
inline constexpr std::uint32_t rigidPlateMaximumCoarseLevelCount = 6U;
inline constexpr std::uint32_t rigidPlateCoarseSentinelSlot = 0xFFFFFFFFU;

// Deterministic chunk size for chunk-local parallel Block-3x3 Gauss-Seidel: depends solely on aggregateCount so 1T and
// NT execute identical triangular solves with exact bitwise parity.
[[nodiscard]] inline constexpr std::uint32_t computeDeterministicAggregateChunkSize(
    std::uint32_t aggregateCount) noexcept {
    if (aggregateCount < rigidPlateParallelAggregateThreshold) {
        return aggregateCount;
    }
    return static_cast<std::uint32_t>(std::clamp<std::size_t>((static_cast<std::size_t>(aggregateCount) + 15U) / 16U,
                                                              64U, rigidPlateParallelAggregateChunkSize));
}

template <typename Callback>
inline void dispatchDeterministicAggregateChunks(std::uint32_t aggregateCount, std::uint32_t parallelThreshold,
                                                 core::WorkQueue* workQueue, Callback&& callback) {
    if (aggregateCount == 0U) {
        return;
    }
    const std::uint32_t chunkSize = computeDeterministicAggregateChunkSize(aggregateCount);
    const std::size_t chunkCount =
        (static_cast<std::size_t>(aggregateCount) + static_cast<std::size_t>(chunkSize) - 1U) /
        static_cast<std::size_t>(chunkSize);
    const auto runChunk = [&](std::size_t chunkIndex) noexcept {
        const std::uint32_t beginAggregate = static_cast<std::uint32_t>(chunkIndex * chunkSize);
        const std::uint32_t endAggregate = static_cast<std::uint32_t>(
            std::min<std::size_t>(static_cast<std::size_t>(beginAggregate) + chunkSize, aggregateCount));
        callback(beginAggregate, endAggregate);
    };
    if (workQueue != nullptr && aggregateCount >= parallelThreshold && chunkCount >= 2U) {
        workQueue->runBatch(chunkCount, runChunk);
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            runChunk(chunkIndex);
        }
    }
}

template <typename Callback>
inline void dispatchAggregateChunks(std::uint32_t aggregateCount, std::uint32_t parallelThreshold,
                                    core::WorkQueue* workQueue, Callback&& callback) {
    if (workQueue != nullptr && aggregateCount >= parallelThreshold) {
        const std::size_t adaptiveChunkSize = std::clamp<std::size_t>(
            (static_cast<std::size_t>(aggregateCount) + 15U) / 16U, 64U, rigidPlateParallelAggregateChunkSize);
        const std::size_t chunkCount =
            (static_cast<std::size_t>(aggregateCount) + adaptiveChunkSize - 1U) / adaptiveChunkSize;
        workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) {
            const std::uint32_t beginAggregate = static_cast<std::uint32_t>(chunkIndex * adaptiveChunkSize);
            const std::uint32_t endAggregate = static_cast<std::uint32_t>(
                std::min<std::size_t>(static_cast<std::size_t>(beginAggregate) + adaptiveChunkSize, aggregateCount));
            callback(beginAggregate, endAggregate);
        });
    } else {
        callback(0U, aggregateCount);
    }
}

[[nodiscard]] inline bool invertSymmetricBlock3x3(const SymmetricBlock3x3Double& matrix,
                                                  SymmetricBlock3x3Double& inverseOut) noexcept {
    const double entry00 = matrix[0];
    const double entry01 = matrix[1];
    const double entry02 = matrix[2];
    const double entry11 = matrix[4];
    const double entry12 = matrix[5];
    const double entry22 = matrix[8];
    const double cofactor00 = entry11 * entry22 - entry12 * entry12;
    const double cofactor01 = entry02 * entry12 - entry01 * entry22;
    const double cofactor02 = entry01 * entry12 - entry02 * entry11;
    const double cofactor11 = entry00 * entry22 - entry02 * entry02;
    const double cofactor12 = entry01 * entry02 - entry00 * entry12;
    const double cofactor22 = entry00 * entry11 - entry01 * entry01;
    const double determinant = entry00 * cofactor00 + entry01 * cofactor01 + entry02 * cofactor02;
    if (!(determinant > 1.0e-60) || !std::isfinite(determinant)) {
        return false;
    }
    const double inverseDeterminant = 1.0 / determinant;
    inverseOut = {
        cofactor00 * inverseDeterminant, cofactor01 * inverseDeterminant, cofactor02 * inverseDeterminant,
        cofactor01 * inverseDeterminant, cofactor11 * inverseDeterminant, cofactor12 * inverseDeterminant,
        cofactor02 * inverseDeterminant, cofactor12 * inverseDeterminant, cofactor22 * inverseDeterminant,
    };
    return true;
}

inline void accumulateBlock3x3(SymmetricBlock3x3Double& destination, const SymmetricBlock3x3Double& source) noexcept {
    for (std::size_t slot = 0U; slot < 9U; ++slot) {
        destination[slot] += source[slot];
    }
}

inline void accumulateOuterProduct3x3(SymmetricBlock3x3Double& destination, const core::Vector3Double& leftVector,
                                      const core::Vector3Double& rightVector, double scale) noexcept {
    const double leftValues[3] = {leftVector.coordinateX, leftVector.coordinateY, leftVector.coordinateZ};
    const double rightValues[3] = {rightVector.coordinateX, rightVector.coordinateY, rightVector.coordinateZ};
    for (std::size_t row = 0U; row < 3U; ++row) {
        const double scaledLeft = scale * leftValues[row];
        destination[row * 3U + 0U] += scaledLeft * rightValues[0];
        destination[row * 3U + 1U] += scaledLeft * rightValues[1];
        destination[row * 3U + 2U] += scaledLeft * rightValues[2];
    }
}

inline void accumulateBasalProjection3x3(SymmetricBlock3x3Double& destination, const core::Vector3Double& surfaceNormal,
                                         double basalStiffness) noexcept {
    const double normalValues[3] = {surfaceNormal.coordinateX, surfaceNormal.coordinateY, surfaceNormal.coordinateZ};
    for (std::size_t row = 0U; row < 3U; ++row) {
        for (std::size_t column = 0U; column < 3U; ++column) {
            const double projection = (row == column ? 1.0 : 0.0) - normalValues[row] * normalValues[column];
            destination[row * 3U + column] += basalStiffness * projection;
        }
    }
}

[[nodiscard]] inline bool finalizeDiagonalBlock3x3(SymmetricBlock3x3Double& diagonalInOut,
                                                   SymmetricBlock3x3Double& inverseOut) noexcept {
    diagonalInOut[1] = diagonalInOut[3] = 0.5 * (diagonalInOut[1] + diagonalInOut[3]);
    diagonalInOut[2] = diagonalInOut[6] = 0.5 * (diagonalInOut[2] + diagonalInOut[6]);
    diagonalInOut[5] = diagonalInOut[7] = 0.5 * (diagonalInOut[5] + diagonalInOut[7]);
    const double maximumDiagonal = std::max({diagonalInOut[0], diagonalInOut[4], diagonalInOut[8], 1.0e-30});
    // Tiny Tikhonov floor guarantees strict SPD on 1-2 cell aggregates whose radial spin axis is null in basal drag.
    const double diagonalFloor = 1.0e-10 * maximumDiagonal;
    diagonalInOut[0] += diagonalFloor;
    diagonalInOut[4] += diagonalFloor;
    diagonalInOut[8] += diagonalFloor;
    return invertSymmetricBlock3x3(diagonalInOut, inverseOut);
}

// Accumulates exact Killing-invariant 3-DOF Euler-pole Galerkin terms for one first-level aggregate using precomputed
// CompactMembraneGeometry neighbor/edge indices and 3D levers (zero scattered 160 B VoronoiSphereEdge reads).
template <typename OnOffDiagonalEdge>
inline void accumulateFirstLevelAggregateGalerkin(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                  const CompactMembraneGeometry& compactGeometry,
                                                  std::span<const double> cellBasalStiffnessNewtonsPerMeter,
                                                  std::span<const double> edgeSpringStiffnessNewtonsPerMeter,
                                                  const RigidPlateMultigridHierarchy& hierarchy,
                                                  std::uint32_t aggregateIndex, SymmetricBlock3x3Double& diagonalOut,
                                                  OnOffDiagonalEdge&& onOffDiagonalEdge,
                                                  bool* sawZeroStiffnessBoundaryEdge = nullptr) {
    diagonalOut = SymmetricBlock3x3Double{};
    const auto* neighborCounts = grid.cellPolygonVertexCounts.data();
    const auto* cellDirections = grid.cellDirections.data();
    const auto* compactNeighbors = compactGeometry.neighborIndices.data();
    const auto* staticLinks = compactGeometry.staticLinks.data();
    const auto* selfLevers = compactGeometry.selfEdgeLevers.data();
    const auto* neighborLevers = compactGeometry.neighborEdgeLevers.data();
    const auto* aggregateByCell = hierarchy.fineCellToFirstLevelAggregate.data();
    const std::uint32_t childBegin = hierarchy.firstLevelChildOffsets[aggregateIndex];
    const std::uint32_t childEnd = hierarchy.firstLevelChildOffsets[static_cast<std::size_t>(aggregateIndex) + 1U];
    for (std::uint32_t childSlot = childBegin; childSlot < childEnd; ++childSlot) {
        const std::uint32_t cellIndex = hierarchy.firstLevelChildCells[childSlot];
        accumulateBasalProjection3x3(diagonalOut, cellDirections[cellIndex],
                                     cellBasalStiffnessNewtonsPerMeter[cellIndex]);
        const std::uint8_t degree = neighborCounts[cellIndex];
        const std::size_t baseSlot = static_cast<std::size_t>(cellIndex) * 6U;
        for (std::uint8_t slot = 0U; slot < degree; ++slot) {
            const std::size_t linkSlot = baseSlot + slot;
            const std::uint32_t neighborCell = compactNeighbors[linkSlot];
            const std::uint32_t neighborAggregate = aggregateByCell[neighborCell];
            if (neighborAggregate == aggregateIndex) {
                continue; // Exact spherical Killing invariance: rigid motion produces zero interior strain.
            }
            const std::uint32_t edgeIndex = staticLinks[linkSlot].edgeIndex;
            const double stiffness = edgeSpringStiffnessNewtonsPerMeter[edgeIndex];
            if (!(stiffness > 0.0)) {
                if (sawZeroStiffnessBoundaryEdge != nullptr) {
                    *sawZeroStiffnessBoundaryEdge = true;
                }
                continue;
            }
            const core::Vector3Double& selfLever = selfLevers[linkSlot];
            const core::Vector3Double& neighborLever = neighborLevers[linkSlot];
            accumulateOuterProduct3x3(diagonalOut, selfLever, selfLever, stiffness);
            onOffDiagonalEdge(edgeIndex, neighborAggregate, selfLever, neighborLever, stiffness);
        }
    }
}

inline void buildChildIndexRanges(std::span<const std::uint32_t> parentByChild, std::uint32_t parentCount,
                                  std::vector<std::uint32_t>& childOffsetsOut,
                                  std::vector<std::uint32_t>& childIndicesOut,
                                  std::vector<std::uint32_t>& writeCursorsScratch) {
    childOffsetsOut.assign(static_cast<std::size_t>(parentCount) + 1U, 0U);
    for (const std::uint32_t parentIndex : parentByChild) {
        ++childOffsetsOut[static_cast<std::size_t>(parentIndex) + 1U];
    }
    for (std::uint32_t parentIndex = 0U; parentIndex < parentCount; ++parentIndex) {
        childOffsetsOut[static_cast<std::size_t>(parentIndex) + 1U] += childOffsetsOut[parentIndex];
    }
    childIndicesOut.resize(parentByChild.size());
    writeCursorsScratch.assign(childOffsetsOut.begin(), childOffsetsOut.end());
    for (std::uint32_t childIndex = 0U; childIndex < static_cast<std::uint32_t>(parentByChild.size()); ++childIndex) {
        childIndicesOut[writeCursorsScratch[parentByChild[childIndex]]++] = childIndex;
    }
}

[[nodiscard]] bool coarsenRigidPlateLevel(RigidPlateMultigridLevel& fineLevel, std::uint32_t coarseAggregateCount,
                                          RigidPlateMultigridLevel& coarseLevelOut);

[[nodiscard]] bool refreshCoarseRigidPlateLevels(RigidPlateMultigridHierarchy& hierarchyInOut,
                                                 core::WorkQueue* workQueue);

void finalizeRigidPlateCoarsestFactorAndWorkspace(RigidPlateMultigridHierarchy& hierarchyInOut,
                                                  RigidPlateMultigridWorkspace& workspaceInOut);

} // namespace derivean::simulation::columnFracture::detail
