// Cohesive SPD thermal linear solver (~410 lines): caches SphericalMultigrid hierarchy across Newton steps
// with strict diagonal-ratio SPD checks, fused PCG SpMV+dot barriers, and Google Highway SIMD (docs/credits.md).
#include "thermal-evolution/fn/SolveLinearThermalSystem.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "spherical-multigrid/fn/BuildScalarMultigrid.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <hwy/highway.h>

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <format>

namespace derivean::simulation::thermalEvolution {
namespace {
namespace highway = hwy::HWY_NAMESPACE;

[[nodiscard]] double horizontalVectorSum(highway::Vec<highway::ScalableTag<double>> vectorValue) noexcept {
    const highway::ScalableTag<double> doubleTag;
    alignas(64) std::array<double, HWY_MAX_LANES_D(highway::ScalableTag<double>)> laneValues{};
    highway::Store(vectorValue, doubleTag, laneValues.data());
    double total = 0.0;
    const std::size_t laneCount = highway::Lanes(doubleTag);
    for (std::size_t lane = 0U; lane < laneCount; ++lane) {
        total += laneValues[lane];
    }
    return total;
}

constexpr std::size_t thermalLinearChunkSize = 1024U;

template <typename Callback>
void dispatchThermalLinearChunks(std::size_t count, core::WorkQueue* workQueue, Callback&& callback) {
    const std::size_t chunkCount = (count + thermalLinearChunkSize - 1U) / thermalLinearChunkSize;
    if (workQueue != nullptr && chunkCount >= 2U) {
        workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) noexcept {
            const std::size_t begin = chunkIndex * thermalLinearChunkSize;
            const std::size_t end = std::min(begin + thermalLinearChunkSize, count);
            callback(chunkIndex, begin, end);
        });
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            const std::size_t begin = chunkIndex * thermalLinearChunkSize;
            const std::size_t end = std::min(begin + thermalLinearChunkSize, count);
            callback(chunkIndex, begin, end);
        }
    }
}

[[nodiscard]] double sumBlockPartials(std::span<const double> blockSums) noexcept {
    world::CompensatedSum total{};
    for (double blockSum : blockSums) {
        world::accumulate(total, blockSum);
    }
    return world::combined(total);
}

[[nodiscard]] double compensatedDotProduct(std::span<const double> first, std::span<const double> second,
                                           std::vector<double>& blockSumsScratch, core::WorkQueue* workQueue) {
    const std::size_t count = first.size();
    const std::size_t chunkCount = (count + thermalLinearChunkSize - 1U) / thermalLinearChunkSize;
    blockSumsScratch.resize(chunkCount);
    const double* left = first.data();
    const double* right = second.data();
    dispatchThermalLinearChunks(
        count, workQueue, [&](std::size_t chunkIndex, std::size_t begin, std::size_t end) noexcept {
            const highway::ScalableTag<double> doubleTag;
            const std::size_t laneCount = highway::Lanes(doubleTag);
            auto sumVector = highway::Zero(doubleTag);
            std::size_t index = begin;
            for (; index + laneCount <= end; index += laneCount) {
                sumVector = highway::MulAdd(highway::LoadU(doubleTag, left + index),
                                            highway::LoadU(doubleTag, right + index), sumVector);
            }
            double localSum = horizontalVectorSum(sumVector);
            for (; index < end; ++index) {
                localSum += left[index] * right[index];
            }
            blockSumsScratch[chunkIndex] = localSum;
        });
    return sumBlockPartials(blockSumsScratch);
}

[[nodiscard]] double applyThermalSystemMatrixAndDot(const ConductanceNetwork& network,
                                                    std::span<const double> systemDiagonal, double substepSeconds,
                                                    std::span<const double> inputVector, std::span<double> outputVector,
                                                    std::vector<double>& blockSumsScratch, core::WorkQueue* workQueue) {
    const std::size_t count = network.cellCount;
    const std::size_t chunkCount = (count + thermalLinearChunkSize - 1U) / thermalLinearChunkSize;
    blockSumsScratch.resize(chunkCount);
    const auto* diagonals = systemDiagonal.data();
    const auto* rowOffsets = network.rowOffsets.data();
    const auto* neighbors = network.neighborCells.data();
    const auto* conductances = network.neighborConductancesWattsPerKelvin.data();
    const auto* input = inputVector.data();
    auto* output = outputVector.data();

    dispatchThermalLinearChunks(
        count, workQueue, [&](std::size_t chunkIndex, std::size_t beginRow, std::size_t endRow) noexcept {
            double localDot = 0.0;
            for (std::size_t row = beginRow; row < endRow; ++row) {
                double neighborSum = 0.0;
                const std::size_t begin = rowOffsets[row];
                const std::size_t end = rowOffsets[row + 1U];
                for (std::size_t entry = begin; entry < end; ++entry) {
                    neighborSum += conductances[entry] * input[neighbors[entry]];
                }
                const double rowSum = diagonals[row] * input[row] - substepSeconds * neighborSum;
                output[row] = rowSum;
                localDot += input[row] * rowSum;
            }
            blockSumsScratch[chunkIndex] = localDot;
        });
    return sumBlockPartials(blockSumsScratch);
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

    const std::size_t chunkCount = (totalCells + thermalLinearChunkSize - 1U) / thermalLinearChunkSize;
    workspace.systemDiagonal.resize(totalCells);
    workspace.inverseDiagonal.resize(totalCells);
    workspace.residual.resize(totalCells);
    workspace.preconditionedResidual.resize(totalCells);
    workspace.searchDirection.resize(totalCells);
    workspace.matrixProduct.resize(totalCells);
    workspace.chunkMaximumConduction.resize(chunkCount);
    workspace.chunkMaximumDiagonalRatio.resize(chunkCount);
    workspace.chunkHasNonZero.resize(chunkCount);

    const bool hasCompatibleCache =
        workspace.cachedMultigridHierarchy.has_value() && workspace.cachedMultigridCellCount == totalCells &&
        workspace.cachedMultigridSubdivisionLevel == network.subdivisionLevel &&
        workspace.cachedMultigridSubstepSeconds == substepSeconds &&
        workspace.cachedMultigridDiagonal.size() == totalCells && workspace.previousLinearIterations <= 8U;

    std::atomic<std::size_t> firstInvalidRow{totalCells};
    dispatchThermalLinearChunks(
        totalCells, workQueue, [&](std::size_t chunkIndex, std::size_t beginRow, std::size_t endRow) noexcept {
            double chunkMaxConduction = 0.0;
            double chunkMaxRatio = 1.0;
            bool chunkNonZero = false;
            for (std::size_t row = beginRow; row < endRow; ++row) {
                const double conductionTerm = substepSeconds * network.diagonalConductanceSumsWattsPerKelvin[row];
                const double diagonal = diagonalBaseTerms[row] + conductionTerm;
                const double rhs = rightHandSide[row];
                if (!(diagonal > 0.0) || !std::isfinite(diagonal) || !std::isfinite(rhs)) {
                    std::size_t expected = firstInvalidRow.load(std::memory_order_relaxed);
                    while (row < expected &&
                           !firstInvalidRow.compare_exchange_weak(expected, row, std::memory_order_relaxed)) {
                    }
                    return;
                }
                workspace.systemDiagonal[row] = diagonal;
                workspace.inverseDiagonal[row] = 1.0 / diagonal;
                workspace.residual[row] = rhs;
                chunkMaxConduction = std::max(chunkMaxConduction, conductionTerm / diagonal);
                if (rhs != 0.0) {
                    chunkNonZero = true;
                }
                if (hasCompatibleCache) {
                    const double cached = workspace.cachedMultigridDiagonal[row];
                    const double ratio = diagonal >= cached ? (diagonal / cached) : (cached / diagonal);
                    chunkMaxRatio = std::max(chunkMaxRatio, ratio);
                }
            }
            workspace.chunkMaximumConduction[chunkIndex] = chunkMaxConduction;
            workspace.chunkMaximumDiagonalRatio[chunkIndex] = chunkMaxRatio;
            workspace.chunkHasNonZero[chunkIndex] = chunkNonZero ? 1U : 0U;
        });

    if (const std::size_t invalidRow = firstInvalidRow.load(std::memory_order_relaxed); invalidRow < totalCells) {
        return std::unexpected(std::format(
            "Linear thermal solver encountered invalid diagonal or right-hand side at cell {}", invalidRow));
    }

    bool hasNonZeroRightHandSide = false;
    double maximumConductionDominance = 0.0;
    double maximumDiagonalRatio = 1.0;
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        hasNonZeroRightHandSide = hasNonZeroRightHandSide || (workspace.chunkHasNonZero[chunkIndex] != 0U);
        maximumConductionDominance = std::max(maximumConductionDominance, workspace.chunkMaximumConduction[chunkIndex]);
        maximumDiagonalRatio = std::max(maximumDiagonalRatio, workspace.chunkMaximumDiagonalRatio[chunkIndex]);
    }
    if (!hasNonZeroRightHandSide) {
        return {};
    }

    if (network.edges.empty() || substepSeconds == 0.0) {
        dispatchThermalLinearChunks(totalCells, workQueue,
                                    [&](std::size_t, std::size_t beginRow, std::size_t endRow) noexcept {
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

    const auto rebuildMultigridCache = [&]() {
        auto builtMultigrid =
            sphericalMultigrid::buildScalarMultigridHierarchy(matrixView, network.subdivisionLevel, 2U, workQueue);
        if (builtMultigrid) {
            workspace.cachedMultigridHierarchy = std::move(*builtMultigrid);
            workspace.cachedMultigridDiagonal = workspace.systemDiagonal;
            workspace.cachedMultigridCellCount = totalCells;
            workspace.cachedMultigridSubdivisionLevel = network.subdivisionLevel;
            workspace.cachedMultigridSubstepSeconds = substepSeconds;
        } else {
            workspace.cachedMultigridHierarchy.reset();
        }
    };

    bool reusedCachedMultigrid = false;
    if (useGeometricMultigrid) {
        if (hasCompatibleCache && maximumDiagonalRatio <= 1.5) {
            // Exact finest inverse diagonal keeps damped Jacobi smoothing strictly SPD for the current Jacobian.
            workspace.cachedMultigridHierarchy->finestInverseDiagonalEntries = workspace.inverseDiagonal;
            reusedCachedMultigrid = true;
        } else {
            rebuildMultigridCache();
        }
    }

    for (int attempt = 0; attempt < 2; ++attempt) {
        const bool activeMultigrid = useGeometricMultigrid && workspace.cachedMultigridHierarchy.has_value();
        double initialPreconditionedNormSquared = 0.0;
        if (activeMultigrid) {
            sphericalMultigrid::applyScalarMultigridPreconditioner(matrixView, *workspace.cachedMultigridHierarchy,
                                                                   workspace.residual, workspace.preconditionedResidual,
                                                                   workspace.multigridWorkspace, workQueue);
            workspace.dotBlockSums.resize(chunkCount);
            dispatchThermalLinearChunks(totalCells, workQueue,
                                        [&](std::size_t chunkIndex, std::size_t beginRow, std::size_t endRow) noexcept {
                                            double localDot = 0.0;
                                            for (std::size_t row = beginRow; row < endRow; ++row) {
                                                const double preconditioned = workspace.preconditionedResidual[row];
                                                workspace.searchDirection[row] = preconditioned;
                                                localDot += workspace.residual[row] * preconditioned;
                                            }
                                            workspace.dotBlockSums[chunkIndex] = localDot;
                                        });
            initialPreconditionedNormSquared = sumBlockPartials(workspace.dotBlockSums);
        } else {
            workspace.dotBlockSums.resize(chunkCount);
            dispatchThermalLinearChunks(
                totalCells, workQueue, [&](std::size_t chunkIndex, std::size_t beginRow, std::size_t endRow) noexcept {
                    double localDot = 0.0;
                    for (std::size_t row = beginRow; row < endRow; ++row) {
                        const double preconditioned = workspace.inverseDiagonal[row] * workspace.residual[row];
                        workspace.preconditionedResidual[row] = preconditioned;
                        workspace.searchDirection[row] = preconditioned;
                        localDot += workspace.residual[row] * preconditioned;
                    }
                    workspace.dotBlockSums[chunkIndex] = localDot;
                });
            initialPreconditionedNormSquared = sumBlockPartials(workspace.dotBlockSums);
        }

        if (!std::isfinite(initialPreconditionedNormSquared)) {
            if (reusedCachedMultigrid && attempt == 0) {
                rebuildMultigridCache();
                reusedCachedMultigrid = false;
                continue;
            }
            return std::unexpected("Linear thermal solver produced non-finite initial preconditioned residual norm");
        }
        if (initialPreconditionedNormSquared <= 0.0) {
            if (reusedCachedMultigrid && attempt == 0) {
                rebuildMultigridCache();
                reusedCachedMultigrid = false;
                continue;
            }
            return {};
        }

        double residualPreconditionedDot = initialPreconditionedNormSquared;
        const double targetPreconditionedNormSquared =
            relativeTolerance * relativeTolerance * initialPreconditionedNormSquared;
        const std::uint32_t iterationLimit = std::max<std::uint32_t>(maximumIterations, 1U);
        bool retryWithFreshMultigrid = false;

        for (std::uint32_t iteration = 0U; iteration < iterationLimit; ++iteration) {
            const double curvature = applyThermalSystemMatrixAndDot(network, workspace.systemDiagonal, substepSeconds,
                                                                    workspace.searchDirection, workspace.matrixProduct,
                                                                    workspace.dotBlockSums, workQueue);
            if (!(curvature > 0.0) || !std::isfinite(curvature)) {
                return std::unexpected("Linear thermal solver encountered non-positive SPD curvature");
            }
            const double stepAlpha = residualPreconditionedDot / curvature;
            if (!std::isfinite(stepAlpha)) {
                return std::unexpected("Linear thermal solver produced non-finite step size");
            }

            double nextResidualPreconditionedDot = 0.0;
            if (activeMultigrid) {
                dispatchThermalLinearChunks(totalCells, workQueue,
                                            [&](std::size_t, std::size_t beginRow, std::size_t endRow) noexcept {
                                                for (std::size_t row = beginRow; row < endRow; ++row) {
                                                    solutionOut[row] += stepAlpha * workspace.searchDirection[row];
                                                    workspace.residual[row] -= stepAlpha * workspace.matrixProduct[row];
                                                }
                                            });
                sphericalMultigrid::applyScalarMultigridPreconditioner(
                    matrixView, *workspace.cachedMultigridHierarchy, workspace.residual,
                    workspace.preconditionedResidual, workspace.multigridWorkspace, workQueue);
                nextResidualPreconditionedDot = compensatedDotProduct(
                    workspace.residual, workspace.preconditionedResidual, workspace.dotBlockSums, workQueue);
            } else {
                workspace.dotBlockSums.resize(chunkCount);
                dispatchThermalLinearChunks(
                    totalCells, workQueue,
                    [&](std::size_t chunkIndex, std::size_t beginRow, std::size_t endRow) noexcept {
                        double localDot = 0.0;
                        for (std::size_t row = beginRow; row < endRow; ++row) {
                            solutionOut[row] += stepAlpha * workspace.searchDirection[row];
                            const double nextResidual =
                                workspace.residual[row] - stepAlpha * workspace.matrixProduct[row];
                            const double preconditioned = workspace.inverseDiagonal[row] * nextResidual;
                            workspace.residual[row] = nextResidual;
                            workspace.preconditionedResidual[row] = preconditioned;
                            localDot += nextResidual * preconditioned;
                        }
                        workspace.dotBlockSums[chunkIndex] = localDot;
                    });
                nextResidualPreconditionedDot = sumBlockPartials(workspace.dotBlockSums);
            }

            iterationsOut = iteration + 1U;
            if (!std::isfinite(nextResidualPreconditionedDot) || nextResidualPreconditionedDot < 0.0) {
                if (reusedCachedMultigrid && attempt == 0) {
                    retryWithFreshMultigrid = true;
                    break;
                }
                return std::unexpected("Linear thermal solver encountered invalid preconditioned residual norm");
            }
            if (nextResidualPreconditionedDot <= targetPreconditionedNormSquared) {
                workspace.previousLinearIterations = iterationsOut;
                return {};
            }

            const double beta = nextResidualPreconditionedDot / residualPreconditionedDot;
            dispatchThermalLinearChunks(totalCells, workQueue,
                                        [&](std::size_t, std::size_t beginRow, std::size_t endRow) noexcept {
                                            for (std::size_t row = beginRow; row < endRow; ++row) {
                                                workspace.searchDirection[row] = workspace.preconditionedResidual[row] +
                                                                                 beta * workspace.searchDirection[row];
                                            }
                                        });
            residualPreconditionedDot = nextResidualPreconditionedDot;
        }

        if (retryWithFreshMultigrid) {
            solutionOut.assign(totalCells, 0.0);
            std::copy(rightHandSide.begin(), rightHandSide.end(), workspace.residual.begin());
            rebuildMultigridCache();
            reusedCachedMultigrid = false;
            continue;
        }

        workspace.previousLinearIterations = iterationsOut;
        const double finalRelativePreconditionedResidual =
            std::sqrt(residualPreconditionedDot / initialPreconditionedNormSquared);
        if (finalRelativePreconditionedResidual <= 10.0 * relativeTolerance) {
            return {};
        }
        return std::unexpected(std::format(
            "Linear thermal PCG failed to converge within {} iterations (rel preconditioned residual {:.3e})",
            iterationLimit, finalRelativePreconditionedResidual));
    }
    return std::unexpected("Linear thermal solver failed after preconditioner refresh");
}

} // namespace derivean::simulation::thermalEvolution
