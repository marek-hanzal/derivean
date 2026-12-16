// Cohesive SPD PCG solver (~303 lines): flat CSR SpMV+dot fusion, Notay (2010) algebraic aggregation
// multigrid dispatch for stiff high-contrast matrices, and deterministic fixed-chunk reductions (1T == NT).
#include "surface-flow/fn/SolveSurfaceFlowLinearSystem.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"
#include "surface-flow/fn/SurfaceFlowAlgebraicMultigrid.hpp"
#include "surface-flow/fn/SurfaceFlowDispatch.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <format>

namespace derivean::simulation::surfaceFlow {
namespace {

[[nodiscard]] double sumChunkPartials(std::span<const double> chunkPartials) noexcept {
    // Strict ordered reduction across fixed chunks guarantees bitwise 1T == NT equality.
    world::CompensatedSum total{};
    for (double value : chunkPartials) {
        world::accumulate(total, value);
    }
    return world::combined(total);
}

void ensurePreparedCompressedMatrix(const SurfaceFlowGraph& graph, std::span<const double> edgeWeights,
                                    SurfaceFlowWorkspace& workspace, core::WorkQueue* workQueue) {
    const std::size_t cellCount = graph.cellAreasSquareMeters.size();
    const std::size_t totalIncidences = graph.cellEdgeIndices.size();
    if (workspace.hasPreparedCompressedMatrix && workspace.compressedRowOffsets.size() == cellCount + 1U &&
        workspace.compressedNeighborCells.size() == totalIncidences &&
        workspace.compressedNeighborWeights.size() == totalIncidences) {
        return;
    }
    workspace.compressedRowOffsets.resize(cellCount + 1U);
    workspace.compressedNeighborCells.resize(totalIncidences);
    workspace.compressedNeighborWeights.resize(totalIncidences);

    const auto* edgesData = graph.edges.data();
    const auto* offsetsData = graph.cellEdgeOffsets.data();
    const auto* edgeIndicesData = graph.cellEdgeIndices.data();
    dispatchSurfaceFlowChunks(cellCount, parallelCellChunkSize, workQueue, [&](std::size_t chunkIndex) {
        const std::size_t begin = chunkIndex * parallelCellChunkSize;
        const std::size_t end = std::min(begin + parallelCellChunkSize, cellCount);
        for (std::size_t row = begin; row < end; ++row) {
            const std::uint32_t incidenceBegin = offsetsData[row];
            const std::uint32_t incidenceEnd = offsetsData[row + 1U];
            workspace.compressedRowOffsets[row] = static_cast<std::size_t>(incidenceBegin);
            for (std::uint32_t incidence = incidenceBegin; incidence < incidenceEnd; ++incidence) {
                const std::uint32_t edgeIndex = edgeIndicesData[incidence];
                const auto& edge = edgesData[edgeIndex];
                workspace.compressedNeighborCells[incidence] =
                    edge.firstCellIndex == static_cast<std::uint32_t>(row) ? edge.secondCellIndex : edge.firstCellIndex;
                workspace.compressedNeighborWeights[incidence] = edgeWeights[edgeIndex];
            }
            std::uint32_t* rowNeighbors = workspace.compressedNeighborCells.data() + incidenceBegin;
            double* rowWeights = workspace.compressedNeighborWeights.data() + incidenceBegin;
            const std::size_t rowDegree = static_cast<std::size_t>(incidenceEnd - incidenceBegin);
            for (std::size_t index = 1U; index < rowDegree; ++index) {
                const std::uint32_t keyCell = rowNeighbors[index];
                const double keyWeight = rowWeights[index];
                std::size_t position = index;
                while (position > 0U && rowNeighbors[position - 1U] > keyCell) {
                    rowNeighbors[position] = rowNeighbors[position - 1U];
                    rowWeights[position] = rowWeights[position - 1U];
                    --position;
                }
                rowNeighbors[position] = keyCell;
                rowWeights[position] = keyWeight;
            }
        }
    });
    workspace.compressedRowOffsets[cellCount] = totalIncidences;
}

[[nodiscard]] double multiplyCompressedSystemMatrixAndDot(
    std::span<const double> diagonalEntries, std::span<const std::size_t> rowOffsets,
    std::span<const std::uint32_t> neighborCells, std::span<const double> neighborWeights,
    std::span<const double> inputVector, std::span<double> outputVector, std::vector<double>* chunkPartials,
    core::WorkQueue* workQueue) {
    const std::size_t cellCount = diagonalEntries.size();
    if (chunkPartials != nullptr) {
        const std::size_t chunkCount = (cellCount + parallelCellChunkSize - 1U) / parallelCellChunkSize;
        chunkPartials->resize(chunkCount);
    }
    const double* diagonals = diagonalEntries.data();
    const std::size_t* offsets = rowOffsets.data();
    const std::uint32_t* neighbors = neighborCells.data();
    const double* weights = neighborWeights.data();
    const double* input = inputVector.data();
    double* output = outputVector.data();

    dispatchSurfaceFlowChunks(cellCount, parallelCellChunkSize, workQueue, [&](std::size_t chunkIndex) {
        const std::size_t begin = chunkIndex * parallelCellChunkSize;
        const std::size_t end = std::min(begin + parallelCellChunkSize, cellCount);
        world::CompensatedSum localDot{};
        for (std::size_t row = begin; row < end; ++row) {
            double rowValue = diagonals[row] * input[row];
            const std::size_t slotBegin = offsets[row];
            const std::size_t slotEnd = offsets[row + 1U];
            for (std::size_t slot = slotBegin; slot < slotEnd; ++slot) {
                rowValue -= weights[slot] * input[neighbors[slot]];
            }
            output[row] = rowValue;
            if (chunkPartials != nullptr) {
                world::accumulate(localDot, input[row] * rowValue);
            }
        }
        if (chunkPartials != nullptr) {
            (*chunkPartials)[chunkIndex] = world::combined(localDot);
        }
    });
    return chunkPartials != nullptr ? sumChunkPartials(*chunkPartials) : 0.0;
}

} // namespace

std::expected<std::uint32_t, std::string> solveSurfaceFlowLinearSystem(
    const SurfaceFlowGraph& graph, std::span<const double> diagonalEntriesSquareMeters,
    std::span<const double> edgeMatrixWeightsSquareMeters, std::span<const double> rightHandSideCubicMeters,
    double relativeTolerance, std::uint32_t maximumIterations, SurfaceFlowWorkspace& workspace,
    std::stop_token cancellation, core::WorkQueue* workQueue) {
    const std::size_t cellCount = graph.cellAreasSquareMeters.size();
    if (cellCount == 0U || diagonalEntriesSquareMeters.size() != cellCount ||
        rightHandSideCubicMeters.size() != cellCount || edgeMatrixWeightsSquareMeters.size() != graph.edges.size()) {
        workspace.hasPreparedCompressedMatrix = false;
        return std::unexpected("Surface-flow linear solver received inconsistent dimensions");
    }
    // Avoid thread-pool dispatch overhead on tiny grids while keeping identical fixed-chunk summation order (1T == NT).
    core::WorkQueue* activeWorkQueue = cellCount >= 8192U ? workQueue : nullptr;
    ensurePreparedCompressedMatrix(graph, edgeMatrixWeightsSquareMeters, workspace, activeWorkQueue);
    workspace.hasPreparedCompressedMatrix = false;

    workspace.deltaDepthMeters.assign(cellCount, 0.0);
    workspace.inverseDiagonal.resize(cellCount);
    workspace.residual.resize(cellCount);
    workspace.preconditionedResidual.resize(cellCount);
    workspace.searchDirection.resize(cellCount);
    workspace.matrixProduct.resize(cellCount);

    bool anyNonZeroRightHandSide = false;
    std::size_t coupledCellCount = 0U;
    double maximumCouplingDominance = 0.0;
    for (std::size_t row = 0U; row < cellCount; ++row) {
        const double diagonal = diagonalEntriesSquareMeters[row];
        const double rightHandSide = rightHandSideCubicMeters[row];
        if (!std::isfinite(diagonal) || !(diagonal > 0.0) || !std::isfinite(rightHandSide)) {
            return std::unexpected(std::format(
                "Surface-flow linear solver encountered invalid diagonal or right-hand side at cell {}", row));
        }
        workspace.inverseDiagonal[row] = 1.0 / diagonal;
        workspace.residual[row] = rightHandSide;
        if (rightHandSide != 0.0) {
            anyNonZeroRightHandSide = true;
        }
        double coupledWeight = 0.0;
        const std::size_t slotBegin = workspace.compressedRowOffsets[row];
        const std::size_t slotEnd = workspace.compressedRowOffsets[row + 1U];
        for (std::size_t slot = slotBegin; slot < slotEnd; ++slot) {
            coupledWeight += workspace.compressedNeighborWeights[slot];
        }
        if (coupledWeight > 0.0) {
            ++coupledCellCount;
            maximumCouplingDominance = std::max(maximumCouplingDominance, coupledWeight / diagonal);
        }
    }

    if (!anyNonZeroRightHandSide) {
        return 0U;
    }
    if (coupledCellCount == 0U) {
        for (std::size_t row = 0U; row < cellCount; ++row) {
            workspace.deltaDepthMeters[row] = workspace.inverseDiagonal[row] * workspace.residual[row];
        }
        return 1U;
    }

    const bool useAlgebraicMultigrid = (graph.sphericalSubdivisionLevel >= 3U && maximumCouplingDominance > 0.90) ||
                                       (coupledCellCount >= 256U && maximumCouplingDominance > 0.999);
    if (useAlgebraicMultigrid) {
        return solveStiffSurfaceFlowWithAlgebraicMultigrid(
            diagonalEntriesSquareMeters, workspace.compressedRowOffsets, workspace.compressedNeighborCells,
            workspace.compressedNeighborWeights, rightHandSideCubicMeters, relativeTolerance, maximumIterations,
            workspace.deltaDepthMeters, cancellation);
    }

    const std::size_t chunkCount = (cellCount + parallelCellChunkSize - 1U) / parallelCellChunkSize;
    workspace.chunkPartialSums.resize(chunkCount);
    dispatchSurfaceFlowChunks(cellCount, parallelCellChunkSize, activeWorkQueue, [&](std::size_t chunkIndex) {
        const std::size_t begin = chunkIndex * parallelCellChunkSize;
        const std::size_t end = std::min(begin + parallelCellChunkSize, cellCount);
        world::CompensatedSum localDot{};
        for (std::size_t row = begin; row < end; ++row) {
            const double preconditioned = workspace.inverseDiagonal[row] * workspace.residual[row];
            workspace.preconditionedResidual[row] = preconditioned;
            workspace.searchDirection[row] = preconditioned;
            world::accumulate(localDot, workspace.residual[row] * preconditioned);
        }
        workspace.chunkPartialSums[chunkIndex] = world::combined(localDot);
    });
    const double initialResidualMagnitudeSquared = sumChunkPartials(workspace.chunkPartialSums);
    if (!std::isfinite(initialResidualMagnitudeSquared) || initialResidualMagnitudeSquared < 0.0) {
        return std::unexpected("Surface-flow linear solver encountered non-finite initial residual magnitude");
    }
    if (initialResidualMagnitudeSquared == 0.0) {
        return 0U;
    }

    double residualPreconditionedDot = initialResidualMagnitudeSquared;
    const double targetResidualMagnitudeSquared =
        relativeTolerance * relativeTolerance * initialResidualMagnitudeSquared;
    const std::uint32_t iterationLimit = std::max<std::uint32_t>(maximumIterations, 1U);

    for (std::uint32_t iteration = 0U; iteration < iterationLimit; ++iteration) {
        if (cancellation.stop_requested()) {
            return std::unexpected("Surface-flow linear solver cancelled");
        }
        if (iteration > 0U && (iteration % 128U) == 0U) {
            // Periodic exact residual refresh and restart eliminate binary64 drift on stiff heterogeneous graphs.
            (void)multiplyCompressedSystemMatrixAndDot(diagonalEntriesSquareMeters, workspace.compressedRowOffsets,
                                                       workspace.compressedNeighborCells,
                                                       workspace.compressedNeighborWeights, workspace.deltaDepthMeters,
                                                       workspace.matrixProduct, nullptr, activeWorkQueue);
            dispatchSurfaceFlowChunks(cellCount, parallelCellChunkSize, activeWorkQueue, [&](std::size_t chunkIndex) {
                const std::size_t begin = chunkIndex * parallelCellChunkSize;
                const std::size_t end = std::min(begin + parallelCellChunkSize, cellCount);
                world::CompensatedSum localDot{};
                for (std::size_t row = begin; row < end; ++row) {
                    const double refreshed = rightHandSideCubicMeters[row] - workspace.matrixProduct[row];
                    const double preconditioned = workspace.inverseDiagonal[row] * refreshed;
                    workspace.residual[row] = refreshed;
                    workspace.preconditionedResidual[row] = preconditioned;
                    workspace.searchDirection[row] = preconditioned;
                    world::accumulate(localDot, refreshed * preconditioned);
                }
                workspace.chunkPartialSums[chunkIndex] = world::combined(localDot);
            });
            residualPreconditionedDot = sumChunkPartials(workspace.chunkPartialSums);
            if (!std::isfinite(residualPreconditionedDot) || residualPreconditionedDot < 0.0) {
                return std::unexpected("Surface-flow linear solver encountered invalid refreshed residual");
            }
            if (residualPreconditionedDot <= targetResidualMagnitudeSquared) {
                return iteration;
            }
        }

        const double curvature = multiplyCompressedSystemMatrixAndDot(
            diagonalEntriesSquareMeters, workspace.compressedRowOffsets, workspace.compressedNeighborCells,
            workspace.compressedNeighborWeights, workspace.searchDirection, workspace.matrixProduct,
            &workspace.chunkPartialSums, activeWorkQueue);
        if (!std::isfinite(curvature) || !(curvature > 0.0)) {
            return std::unexpected("Surface-flow linear solver encountered non-positive symmetric definite curvature");
        }
        const double stepLength = residualPreconditionedDot / curvature;
        if (!std::isfinite(stepLength)) {
            return std::unexpected("Surface-flow linear solver produced non-finite step length");
        }

        dispatchSurfaceFlowChunks(cellCount, parallelCellChunkSize, activeWorkQueue, [&](std::size_t chunkIndex) {
            const std::size_t begin = chunkIndex * parallelCellChunkSize;
            const std::size_t end = std::min(begin + parallelCellChunkSize, cellCount);
            world::CompensatedSum localDot{};
            for (std::size_t row = begin; row < end; ++row) {
                workspace.deltaDepthMeters[row] += stepLength * workspace.searchDirection[row];
                const double nextResidual = workspace.residual[row] - stepLength * workspace.matrixProduct[row];
                const double preconditioned = workspace.inverseDiagonal[row] * nextResidual;
                workspace.residual[row] = nextResidual;
                workspace.preconditionedResidual[row] = preconditioned;
                world::accumulate(localDot, nextResidual * preconditioned);
            }
            workspace.chunkPartialSums[chunkIndex] = world::combined(localDot);
        });
        const double nextResidualDot = sumChunkPartials(workspace.chunkPartialSums);
        if (!std::isfinite(nextResidualDot) || nextResidualDot < 0.0) {
            return std::unexpected("Surface-flow linear solver encountered invalid preconditioned residual");
        }
        if (nextResidualDot <= targetResidualMagnitudeSquared) {
            return iteration + 1U;
        }

        const double directionScale = nextResidualDot / residualPreconditionedDot;
        dispatchSurfaceFlowChunks(cellCount, parallelCellChunkSize, activeWorkQueue, [&](std::size_t chunkIndex) {
            const std::size_t begin = chunkIndex * parallelCellChunkSize;
            const std::size_t end = std::min(begin + parallelCellChunkSize, cellCount);
            for (std::size_t row = begin; row < end; ++row) {
                workspace.searchDirection[row] =
                    workspace.preconditionedResidual[row] + directionScale * workspace.searchDirection[row];
            }
        });
        residualPreconditionedDot = nextResidualDot;
    }

    const double finalRelativeResidual = std::sqrt(residualPreconditionedDot / initialResidualMagnitudeSquared);
    if (finalRelativeResidual <= std::max(10.0 * relativeTolerance, 1.0e-5)) {
        return iterationLimit;
    }
    return std::unexpected(
        std::format("Surface-flow PCG failed to converge within {} iterations (relative residual {:.3e})",
                    iterationLimit, finalRelativeResidual));
}

} // namespace derivean::simulation::surfaceFlow
