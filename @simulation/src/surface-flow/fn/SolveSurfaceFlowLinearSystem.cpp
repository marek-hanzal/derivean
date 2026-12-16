#include "surface-flow/fn/SolveSurfaceFlowLinearSystem.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"
#include "surface-flow/fn/SurfaceFlowDispatch.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <format>

namespace derivean::simulation::surfaceFlow {
namespace {

[[nodiscard]] double deterministicDotProduct(std::span<const double> firstVector, std::span<const double> secondVector,
                                             std::vector<double>& chunkPartials, core::WorkQueue* workQueue) {
    const std::size_t count = firstVector.size();
    const std::size_t chunkCount = (count + parallelCellChunkSize - 1U) / parallelCellChunkSize;
    chunkPartials.resize(chunkCount);

    dispatchSurfaceFlowChunks(count, parallelCellChunkSize, workQueue, [&](std::size_t chunkIndex) {
        const std::size_t begin = chunkIndex * parallelCellChunkSize;
        const std::size_t end = std::min(begin + parallelCellChunkSize, count);
        world::CompensatedSum localSum{};
        for (std::size_t index = begin; index < end; ++index) {
            world::accumulate(localSum, firstVector[index] * secondVector[index]);
        }
        chunkPartials[chunkIndex] = world::combined(localSum);
    });

    // Strict ordered reduction across fixed chunks guarantees bitwise 1T == NT equality.
    world::CompensatedSum total{};
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        world::accumulate(total, chunkPartials[chunkIndex]);
    }
    return world::combined(total);
}

void multiplySystemMatrix(const SurfaceFlowGraph& graph, std::span<const double> diagonalEntries,
                          std::span<const double> edgeWeights, std::span<const double> inputVector,
                          std::span<double> outputVector, core::WorkQueue* workQueue) {
    const std::size_t cellCount = graph.cellAreasSquareMeters.size();
    const auto* edgesData = graph.edges.data();
    const auto* offsetsData = graph.cellEdgeOffsets.data();
    const auto* edgeIndicesData = graph.cellEdgeIndices.data();

    dispatchSurfaceFlowChunks(cellCount, parallelCellChunkSize, workQueue, [&](std::size_t chunkIndex) {
        const std::size_t begin = chunkIndex * parallelCellChunkSize;
        const std::size_t end = std::min(begin + parallelCellChunkSize, cellCount);
        for (std::size_t row = begin; row < end; ++row) {
            double rowValue = diagonalEntries[row] * inputVector[row];
            const std::uint32_t incidenceBegin = offsetsData[row];
            const std::uint32_t incidenceEnd = offsetsData[row + 1U];
            for (std::uint32_t incidence = incidenceBegin; incidence < incidenceEnd; ++incidence) {
                const std::uint32_t edgeIndex = edgeIndicesData[incidence];
                const double weight = edgeWeights[edgeIndex];
                if (weight <= 0.0) {
                    continue;
                }
                const auto& edge = edgesData[edgeIndex];
                const std::uint32_t neighbor =
                    edge.firstCellIndex == static_cast<std::uint32_t>(row) ? edge.secondCellIndex : edge.firstCellIndex;
                rowValue -= weight * inputVector[neighbor];
            }
            outputVector[row] = rowValue;
        }
    });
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
        return std::unexpected("Surface-flow linear solver received inconsistent dimensions");
    }
    // Avoid thread-pool barrier overhead inside tight PCG iterations for small/medium planetary grids while
    // keeping identical fixed-chunk summation order (100% bitwise 1T == NT).
    core::WorkQueue* activeWorkQueue = cellCount >= 8192U ? workQueue : nullptr;

    workspace.deltaDepthMeters.assign(cellCount, 0.0);
    workspace.inverseDiagonal.resize(cellCount);
    workspace.residual.resize(cellCount);
    workspace.preconditionedResidual.resize(cellCount);
    workspace.searchDirection.resize(cellCount);
    workspace.matrixProduct.resize(cellCount);

    bool anyNonZeroRightHandSide = false;
    for (std::size_t row = 0U; row < cellCount; ++row) {
        const double diagonal = diagonalEntriesSquareMeters[row];
        const double rightHandSide = rightHandSideCubicMeters[row];
        if (!std::isfinite(diagonal) || !(diagonal > 0.0) || !std::isfinite(rightHandSide)) {
            return std::unexpected(std::format(
                "Surface-flow linear solver encountered invalid diagonal or right-hand side at cell {}", row));
        }
        workspace.inverseDiagonal[row] = 1.0 / diagonal;
        workspace.residual[row] = rightHandSide;
        workspace.preconditionedResidual[row] = workspace.inverseDiagonal[row] * rightHandSide;
        workspace.searchDirection[row] = workspace.preconditionedResidual[row];
        if (rightHandSide != 0.0) {
            anyNonZeroRightHandSide = true;
        }
    }

    if (!anyNonZeroRightHandSide) {
        return 0U;
    }

    bool anyCoupledEdge = false;
    for (double weight : edgeMatrixWeightsSquareMeters) {
        if (weight > 0.0) {
            anyCoupledEdge = true;
            break;
        }
    }
    if (!anyCoupledEdge) {
        workspace.deltaDepthMeters = workspace.preconditionedResidual;
        return 1U;
    }

    const double initialResidualMagnitudeSquared = deterministicDotProduct(
        workspace.residual, workspace.preconditionedResidual, workspace.chunkPartialSums, activeWorkQueue);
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
            multiplySystemMatrix(graph, diagonalEntriesSquareMeters, edgeMatrixWeightsSquareMeters,
                                 workspace.deltaDepthMeters, workspace.matrixProduct, activeWorkQueue);
            dispatchSurfaceFlowChunks(cellCount, parallelCellChunkSize, activeWorkQueue, [&](std::size_t chunkIndex) {
                const std::size_t begin = chunkIndex * parallelCellChunkSize;
                const std::size_t end = std::min(begin + parallelCellChunkSize, cellCount);
                for (std::size_t row = begin; row < end; ++row) {
                    workspace.residual[row] = rightHandSideCubicMeters[row] - workspace.matrixProduct[row];
                    workspace.preconditionedResidual[row] = workspace.inverseDiagonal[row] * workspace.residual[row];
                    workspace.searchDirection[row] = workspace.preconditionedResidual[row];
                }
            });
            residualPreconditionedDot = deterministicDotProduct(workspace.residual, workspace.preconditionedResidual,
                                                                workspace.chunkPartialSums, activeWorkQueue);
            if (!std::isfinite(residualPreconditionedDot) || residualPreconditionedDot < 0.0) {
                return std::unexpected("Surface-flow linear solver encountered invalid refreshed residual");
            }
            if (residualPreconditionedDot <= targetResidualMagnitudeSquared) {
                return iteration;
            }
        }
        multiplySystemMatrix(graph, diagonalEntriesSquareMeters, edgeMatrixWeightsSquareMeters,
                             workspace.searchDirection, workspace.matrixProduct, activeWorkQueue);
        const double curvature = deterministicDotProduct(workspace.searchDirection, workspace.matrixProduct,
                                                         workspace.chunkPartialSums, activeWorkQueue);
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
            for (std::size_t row = begin; row < end; ++row) {
                workspace.deltaDepthMeters[row] += stepLength * workspace.searchDirection[row];
                workspace.residual[row] -= stepLength * workspace.matrixProduct[row];
                workspace.preconditionedResidual[row] = workspace.inverseDiagonal[row] * workspace.residual[row];
            }
        });

        const double nextResidualDot = deterministicDotProduct(workspace.residual, workspace.preconditionedResidual,
                                                               workspace.chunkPartialSums, activeWorkQueue);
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
