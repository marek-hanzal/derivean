#include "thermal-evolution/fn/SolveLinearThermalSystem.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "spherical-multigrid/fn/BuildScalarMultigrid.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <format>
#include <optional>

namespace derivean::simulation::thermalEvolution {
namespace {

constexpr std::size_t thermalLinearChunkSize = 2048U;

template <typename Callback>
void dispatchThermalRows(std::size_t count, core::WorkQueue* workQueue, Callback&& callback) {
    if (workQueue != nullptr && count >= 2U * thermalLinearChunkSize) {
        const std::size_t chunkCount = (count + thermalLinearChunkSize - 1U) / thermalLinearChunkSize;
        workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) noexcept {
            const std::size_t begin = chunkIndex * thermalLinearChunkSize;
            const std::size_t end = std::min(begin + thermalLinearChunkSize, count);
            callback(begin, end);
        });
    } else {
        callback(0U, count);
    }
}

[[nodiscard]] double compensatedDotProduct(std::span<const double> first, std::span<const double> second,
                                           std::vector<double>& blockSumsScratch, core::WorkQueue* workQueue) {
    constexpr std::size_t blockLength = 256U;
    const std::size_t count = first.size();
    const std::size_t blockCount = (count + blockLength - 1U) / blockLength;
    blockSumsScratch.resize(blockCount);
    const double* left = first.data();
    const double* right = second.data();
    const auto computeBlock = [&](std::size_t blockIndex) noexcept {
        const std::size_t begin = blockIndex * blockLength;
        const std::size_t end = std::min(begin + blockLength, count);
        double localSum = 0.0;
        for (std::size_t index = begin; index < end; ++index) {
            localSum += left[index] * right[index];
        }
        blockSumsScratch[blockIndex] = localSum;
    };
    if (workQueue != nullptr && blockCount >= 8U) {
        workQueue->runBatch(blockCount, computeBlock);
    } else {
        for (std::size_t blockIndex = 0U; blockIndex < blockCount; ++blockIndex) {
            computeBlock(blockIndex);
        }
    }
    world::CompensatedSum total{};
    for (double blockSum : blockSumsScratch) {
        world::accumulate(total, blockSum);
    }
    return world::combined(total);
}

void applyThermalSystemMatrix(const ConductanceNetwork& network, std::span<const double> systemDiagonal,
                              double substepSeconds, std::span<const double> inputVector,
                              std::span<double> outputVector, core::WorkQueue* workQueue) {
    const auto* diagonals = systemDiagonal.data();
    const auto* rowOffsets = network.rowOffsets.data();
    const auto* neighbors = network.neighborCells.data();
    const auto* conductances = network.neighborConductancesWattsPerKelvin.data();
    const auto* input = inputVector.data();
    auto* output = outputVector.data();

    dispatchThermalRows(network.cellCount, workQueue, [&](std::size_t beginRow, std::size_t endRow) noexcept {
        for (std::size_t row = beginRow; row < endRow; ++row) {
            double rowSum = diagonals[row] * input[row];
            const std::size_t begin = rowOffsets[row];
            const std::size_t end = rowOffsets[row + 1U];
            for (std::size_t entry = begin; entry < end; ++entry) {
                rowSum -= substepSeconds * conductances[entry] * input[neighbors[entry]];
            }
            output[row] = rowSum;
        }
    });
}

} // namespace

std::expected<void, std::string> solveLinearThermalSystem(const ConductanceNetwork& network,
                                                          std::span<const double> diagonalBaseTerms,
                                                          double substepSeconds, std::span<const double> rightHandSide,
                                                          double relativeTolerance, std::uint32_t maximumIterations,
                                                          LinearSolverWorkspace& workspace,
                                                          std::vector<double>& solutionOut,
                                                          std::uint32_t& iterationsOut, core::WorkQueue* workQueue) {
    const std::size_t totalCells = network.cellCount;
    if (totalCells == 0U || diagonalBaseTerms.size() != totalCells || rightHandSide.size() != totalCells ||
        !(substepSeconds >= 0.0) || !std::isfinite(substepSeconds)) {
        return std::unexpected("Linear thermal solver received invalid system dimensions or substep duration");
    }

    solutionOut.assign(totalCells, 0.0);
    iterationsOut = 0U;

    workspace.systemDiagonal.resize(totalCells);
    workspace.inverseDiagonal.resize(totalCells);
    workspace.residual.resize(totalCells);
    workspace.preconditionedResidual.resize(totalCells);
    workspace.searchDirection.resize(totalCells);
    workspace.matrixProduct.resize(totalCells);

    bool hasNonZeroRightHandSide = false;
    double maximumConductionDominance = 0.0;
    for (std::size_t row = 0U; row < totalCells; ++row) {
        const double conductionTerm = substepSeconds * network.diagonalConductanceSumsWattsPerKelvin[row];
        const double diagonal = diagonalBaseTerms[row] + conductionTerm;
        if (!(diagonal > 0.0) || !std::isfinite(diagonal) || !std::isfinite(rightHandSide[row])) {
            return std::unexpected(
                std::format("Linear thermal solver encountered invalid diagonal or right-hand side at cell {}", row));
        }
        workspace.systemDiagonal[row] = diagonal;
        workspace.inverseDiagonal[row] = 1.0 / diagonal;
        workspace.residual[row] = rightHandSide[row];
        maximumConductionDominance = std::max(maximumConductionDominance, conductionTerm / diagonal);
        if (rightHandSide[row] != 0.0) {
            hasNonZeroRightHandSide = true;
        }
    }

    if (!hasNonZeroRightHandSide) {
        return {};
    }

    if (network.edges.empty() || substepSeconds == 0.0) {
        dispatchThermalRows(totalCells, workQueue, [&](std::size_t beginRow, std::size_t endRow) noexcept {
            for (std::size_t row = beginRow; row < endRow; ++row) {
                solutionOut[row] = workspace.inverseDiagonal[row] * workspace.residual[row];
            }
        });
        iterationsOut = 1U;
        return {};
    }

    const bool useGeometricMultigrid =
        network.subdivisionLevel >= 3U && network.columnCount > 0U && network.radialLayerCount > 0U &&
        totalCells == 1U + static_cast<std::size_t>(network.columnCount) * network.radialLayerCount &&
        maximumConductionDominance > 0.90;

    std::optional<sphericalMultigrid::ScalarMultigridHierarchy> multigridHierarchy;
    const sphericalMultigrid::ScalarMatrixView matrixView{
        .cellCount = totalCells,
        .columnCount = network.columnCount,
        .radialLayerCount = network.radialLayerCount,
        .hasCentralCore = true,
        .conductanceScale = substepSeconds,
        .diagonalEntries = workspace.systemDiagonal,
        .rowOffsets = network.rowOffsets,
        .neighborCells = network.neighborCells,
        .neighborConductances = network.neighborConductancesWattsPerKelvin,
    };
    if (useGeometricMultigrid) {
        auto builtMultigrid =
            sphericalMultigrid::buildScalarMultigridHierarchy(matrixView, network.subdivisionLevel, 2U, workQueue);
        if (builtMultigrid) {
            multigridHierarchy = std::move(*builtMultigrid);
        }
    }

    const auto applyPreconditioner = [&](std::span<const double> inputVector, std::span<double> outputVector) {
        if (multigridHierarchy) {
            sphericalMultigrid::applyScalarMultigridPreconditioner(
                matrixView, *multigridHierarchy, inputVector, outputVector, workspace.multigridWorkspace, workQueue);
            return;
        }
        dispatchThermalRows(totalCells, workQueue, [&](std::size_t beginRow, std::size_t endRow) noexcept {
            for (std::size_t row = beginRow; row < endRow; ++row) {
                outputVector[row] = workspace.inverseDiagonal[row] * inputVector[row];
            }
        });
    };

    applyPreconditioner(workspace.residual, workspace.preconditionedResidual);
    workspace.searchDirection = workspace.preconditionedResidual;

    const double initialPreconditionedNormSquared =
        compensatedDotProduct(workspace.residual, workspace.preconditionedResidual, workspace.dotBlockSums, workQueue);
    if (!std::isfinite(initialPreconditionedNormSquared)) {
        return std::unexpected("Linear thermal solver produced non-finite initial preconditioned residual norm");
    }
    if (initialPreconditionedNormSquared <= 0.0) {
        return {};
    }

    double residualPreconditionedDot = initialPreconditionedNormSquared;
    const double targetPreconditionedNormSquared =
        relativeTolerance * relativeTolerance * initialPreconditionedNormSquared;
    const std::uint32_t iterationLimit = std::max<std::uint32_t>(maximumIterations, 1U);

    for (std::uint32_t iteration = 0U; iteration < iterationLimit; ++iteration) {
        applyThermalSystemMatrix(network, workspace.systemDiagonal, substepSeconds, workspace.searchDirection,
                                 workspace.matrixProduct, workQueue);
        const double curvature = compensatedDotProduct(workspace.searchDirection, workspace.matrixProduct,
                                                       workspace.dotBlockSums, workQueue);
        if (!(curvature > 0.0) || !std::isfinite(curvature)) {
            return std::unexpected("Linear thermal solver encountered non-positive SPD curvature");
        }
        const double stepAlpha = residualPreconditionedDot / curvature;
        if (!std::isfinite(stepAlpha)) {
            return std::unexpected("Linear thermal solver produced non-finite step size");
        }

        dispatchThermalRows(totalCells, workQueue, [&](std::size_t beginRow, std::size_t endRow) noexcept {
            for (std::size_t row = beginRow; row < endRow; ++row) {
                solutionOut[row] += stepAlpha * workspace.searchDirection[row];
                workspace.residual[row] -= stepAlpha * workspace.matrixProduct[row];
            }
        });
        applyPreconditioner(workspace.residual, workspace.preconditionedResidual);
        iterationsOut = iteration + 1U;

        const double nextResidualPreconditionedDot = compensatedDotProduct(
            workspace.residual, workspace.preconditionedResidual, workspace.dotBlockSums, workQueue);
        if (!std::isfinite(nextResidualPreconditionedDot) || nextResidualPreconditionedDot < 0.0) {
            return std::unexpected("Linear thermal solver encountered invalid preconditioned residual norm");
        }
        if (nextResidualPreconditionedDot <= targetPreconditionedNormSquared) {
            return {};
        }

        const double beta = nextResidualPreconditionedDot / residualPreconditionedDot;
        dispatchThermalRows(totalCells, workQueue, [&](std::size_t beginRow, std::size_t endRow) noexcept {
            for (std::size_t row = beginRow; row < endRow; ++row) {
                workspace.searchDirection[row] =
                    workspace.preconditionedResidual[row] + beta * workspace.searchDirection[row];
            }
        });
        residualPreconditionedDot = nextResidualPreconditionedDot;
    }

    const double finalRelativePreconditionedResidual =
        std::sqrt(residualPreconditionedDot / initialPreconditionedNormSquared);
    if (finalRelativePreconditionedResidual <= 10.0 * relativeTolerance) {
        return {};
    }
    return std::unexpected(
        std::format("Linear thermal PCG failed to converge within {} iterations (rel preconditioned residual {:.3e})",
                    iterationLimit, finalRelativePreconditionedResidual));
}

} // namespace derivean::simulation::thermalEvolution
