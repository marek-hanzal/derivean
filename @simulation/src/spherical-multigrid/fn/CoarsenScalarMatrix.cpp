#include "spherical-multigrid/fn/CoarsenScalarMatrix.hpp"

#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>
#include <vector>

namespace derivean::simulation::sphericalMultigrid {
namespace {

struct NeighborConductancePair {
    std::uint32_t neighborCell = 0U;
    double conductance = 0.0;
};

struct CoarsenedScalarChunk {
    std::vector<std::uint32_t> rowNeighborCounts;
    std::vector<std::uint32_t> rowLowerCounts;
    std::vector<std::uint32_t> neighborCells;
    std::vector<double> neighborConductances;
};

[[nodiscard]] std::uint32_t mapFineCellToCoarseCell(std::uint32_t fineCellIndex, bool hasCentralCore,
                                                    std::uint32_t radialLayerCount,
                                                    std::span<const std::uint32_t> parentCoarseColumns) noexcept {
    if (hasCentralCore) {
        if (fineCellIndex == 0U) {
            return 0U;
        }
        const std::uint32_t shifted = fineCellIndex - 1U;
        return 1U + parentCoarseColumns[shifted / radialLayerCount] * radialLayerCount + (shifted % radialLayerCount);
    }
    return parentCoarseColumns[fineCellIndex / radialLayerCount] * radialLayerCount +
           (fineCellIndex % radialLayerCount);
}

} // namespace

std::expected<ScalarMultigridLevel, std::string> coarsenScalarLevel(const ScalarMatrixView& fineMatrix,
                                                                    const SphericalHierarchyTransfer& transfer,
                                                                    core::WorkQueue* workQueue) {
    const std::uint32_t coarseColumnCount = transfer.coarseCellCount;
    const std::uint32_t layerCount = fineMatrix.radialLayerCount;
    const bool hasCore = fineMatrix.hasCentralCore;
    const std::size_t coarseCellCount = (hasCore ? 1U : 0U) + static_cast<std::size_t>(coarseColumnCount) * layerCount;

    ScalarMultigridLevel coarseLevel{};
    coarseLevel.cellCount = coarseCellCount;
    coarseLevel.columnCount = coarseColumnCount;
    coarseLevel.diagonalEntries.resize(coarseCellCount, 0.0);
    coarseLevel.inverseDiagonalEntries.resize(coarseCellCount, 0.0);
    coarseLevel.rowOffsets.resize(coarseCellCount + 1U, 0U);
    coarseLevel.lowerTriangleEnds.resize(coarseCellCount, 0U);

    const double scale = fineMatrix.conductanceScale;
    const auto& childOffsets = transfer.fineChildrenOffsetsByCoarseCell;
    const auto& fineChildren = transfer.fineChildrenByCoarseCell;
    const auto& parentColumns = transfer.parentCoarseCellByFineCell;

    const auto buildCoarseCellRow = [&](std::size_t coarseCell, std::vector<NeighborConductancePair>& rowBuffer,
                                        std::uint32_t& lowerCountOut) -> bool {
        rowBuffer.clear();
        double excessDiagonalSum = 0.0;
        const auto processFineCell = [&](std::uint32_t fineCell) {
            const std::size_t rowBegin = fineMatrix.rowOffsets[fineCell];
            const std::size_t rowEnd = fineMatrix.rowOffsets[static_cast<std::size_t>(fineCell) + 1U];
            double fineOffDiagonalSum = 0.0;
            for (std::size_t entry = rowBegin; entry < rowEnd; ++entry) {
                const double conductance = scale * fineMatrix.neighborConductances[entry];
                if (!(conductance > 0.0)) {
                    continue;
                }
                fineOffDiagonalSum += conductance;
                const std::uint32_t coarseNeighbor =
                    mapFineCellToCoarseCell(fineMatrix.neighborCells[entry], hasCore, layerCount, parentColumns);
                if (coarseNeighbor == static_cast<std::uint32_t>(coarseCell)) {
                    continue;
                }
                bool merged = false;
                for (auto& existing : rowBuffer) {
                    if (existing.neighborCell == coarseNeighbor) {
                        existing.conductance += conductance;
                        merged = true;
                        break;
                    }
                }
                if (!merged) {
                    rowBuffer.push_back({coarseNeighbor, conductance});
                }
            }
            excessDiagonalSum += std::max(0.0, fineMatrix.diagonalEntries[fineCell] - fineOffDiagonalSum);
        };

        if (hasCore && coarseCell == 0U) {
            processFineCell(0U);
        } else {
            const std::size_t shifted = hasCore ? (coarseCell - 1U) : coarseCell;
            const std::uint32_t coarseColumn = static_cast<std::uint32_t>(shifted / layerCount);
            const std::uint32_t layer = static_cast<std::uint32_t>(shifted % layerCount);
            const std::uint32_t cellOffset = hasCore ? 1U : 0U;
            const std::uint32_t childBegin = childOffsets[coarseColumn];
            const std::uint32_t childEnd = childOffsets[static_cast<std::size_t>(coarseColumn) + 1U];
            for (std::uint32_t slot = childBegin; slot < childEnd; ++slot) {
                processFineCell(cellOffset + fineChildren[slot] * layerCount + layer);
            }
        }

        std::ranges::sort(rowBuffer, {}, &NeighborConductancePair::neighborCell);
        double coarseOffDiagonalSum = 0.0;
        std::uint32_t lowerCount = 0U;
        for (const auto& pair : rowBuffer) {
            coarseOffDiagonalSum += pair.conductance;
            if (pair.neighborCell < static_cast<std::uint32_t>(coarseCell)) {
                ++lowerCount;
            }
        }
        lowerCountOut = lowerCount;
        const double diagonal = excessDiagonalSum + coarseOffDiagonalSum;
        if (!(diagonal > 0.0) || !std::isfinite(diagonal)) {
            return false;
        }
        coarseLevel.diagonalEntries[coarseCell] = diagonal;
        coarseLevel.inverseDiagonalEntries[coarseCell] = 1.0 / diagonal;
        return true;
    };

    constexpr std::size_t chunkSize = 1024U;
    constexpr std::size_t parallelCoarsenThreshold = 4096U;
    const std::size_t chunkCount = (coarseCellCount + chunkSize - 1U) / chunkSize;
    std::vector<CoarsenedScalarChunk> chunks(chunkCount);
    std::atomic<std::size_t> firstFailedCell{coarseCellCount};

    const auto runChunk = [&](std::size_t chunkIndex) {
        const std::size_t beginCell = chunkIndex * chunkSize;
        const std::size_t endCell = std::min(beginCell + chunkSize, coarseCellCount);
        auto& chunk = chunks[chunkIndex];
        chunk.rowNeighborCounts.resize(endCell - beginCell, 0U);
        chunk.rowLowerCounts.resize(endCell - beginCell, 0U);
        chunk.neighborCells.reserve((endCell - beginCell) * 8U);
        chunk.neighborConductances.reserve((endCell - beginCell) * 8U);

        std::vector<NeighborConductancePair> rowBuffer;
        rowBuffer.reserve(24U);
        for (std::size_t coarseCell = beginCell; coarseCell < endCell; ++coarseCell) {
            std::uint32_t lowerCount = 0U;
            if (!buildCoarseCellRow(coarseCell, rowBuffer, lowerCount)) {
                std::size_t expected = firstFailedCell.load(std::memory_order_relaxed);
                while (coarseCell < expected &&
                       !firstFailedCell.compare_exchange_weak(expected, coarseCell, std::memory_order_relaxed)) {
                }
                return;
            }
            chunk.rowNeighborCounts[coarseCell - beginCell] = static_cast<std::uint32_t>(rowBuffer.size());
            chunk.rowLowerCounts[coarseCell - beginCell] = lowerCount;
            for (const auto& pair : rowBuffer) {
                chunk.neighborCells.push_back(pair.neighborCell);
                chunk.neighborConductances.push_back(pair.conductance);
            }
        }
    };

    if (workQueue != nullptr && coarseCellCount >= parallelCoarsenThreshold && chunkCount >= 2U) {
        workQueue->runBatch(chunkCount, runChunk);
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            runChunk(chunkIndex);
        }
    }

    if (const std::size_t failed = firstFailedCell.load(std::memory_order_relaxed); failed < coarseCellCount) {
        return std::unexpected(
            std::format("Scalar multigrid coarsening encountered invalid diagonal at cell {}", failed));
    }

    std::size_t totalEntries = 0U;
    std::vector<std::size_t> chunkWriteOffsets(chunkCount, 0U);
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        chunkWriteOffsets[chunkIndex] = totalEntries;
        const std::size_t beginCell = chunkIndex * chunkSize;
        const auto& counts = chunks[chunkIndex].rowNeighborCounts;
        const auto& lowers = chunks[chunkIndex].rowLowerCounts;
        for (std::size_t localIndex = 0U; localIndex < counts.size(); ++localIndex) {
            coarseLevel.rowOffsets[beginCell + localIndex] = totalEntries;
            coarseLevel.lowerTriangleEnds[beginCell + localIndex] = totalEntries + lowers[localIndex];
            totalEntries += counts[localIndex];
        }
    }
    coarseLevel.rowOffsets[coarseCellCount] = totalEntries;
    coarseLevel.neighborCells.resize(totalEntries);
    coarseLevel.neighborConductances.resize(totalEntries);

    const auto copyChunk = [&](std::size_t chunkIndex) noexcept {
        const auto& chunk = chunks[chunkIndex];
        std::copy(chunk.neighborCells.begin(), chunk.neighborCells.end(),
                  coarseLevel.neighborCells.begin() + static_cast<std::ptrdiff_t>(chunkWriteOffsets[chunkIndex]));
        std::copy(chunk.neighborConductances.begin(), chunk.neighborConductances.end(),
                  coarseLevel.neighborConductances.begin() +
                      static_cast<std::ptrdiff_t>(chunkWriteOffsets[chunkIndex]));
    };
    if (workQueue != nullptr && chunkCount >= 2U) {
        workQueue->runBatch(chunkCount, copyChunk);
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            copyChunk(chunkIndex);
        }
    }
    return coarseLevel;
}

} // namespace derivean::simulation::sphericalMultigrid
