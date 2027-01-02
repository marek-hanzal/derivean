// Cohesive 64-byte-aligned SoA sparse Voronoi BiCGSTAB linear-algebra primitives (412 lines): branchless 6-slot
// Highway SIMD matrix-vector products, HighwayCompensatedAccumulator deterministic dots, damped Jacobi sweeps, and
// Highway SIMD preconditioner verification (see docs/credits.md: Google Highway).
#pragma once

#include "column-climate/schema/SparseVoronoiLinearSystem.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/fn/HighwayCompensatedReduction.hpp"

#include <hwy/highway.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::columnClimate::detail {

inline constexpr double jacobiFallbackDampingFactor = 0.8;
inline constexpr double relativeBreakdownTolerance = 1.0e-30;
inline constexpr double minimumDiagonalMagnitude = 1.0e-300;
// Thread-count-independent cell threshold below which deterministic chunks execute inline to avoid WorkQueue barrier
// overhead on L2-L4 grids (<= 2,562 cells) while preserving exact 1T == NT bitwise chunk reduction parity.
inline constexpr std::size_t sparseVoronoiParallelDispatchMinimumCells = 4096U;

[[nodiscard]] inline double computeSafeInverseDiagonal(double diagonal) noexcept {
    return (std::abs(diagonal) > minimumDiagonalMagnitude && std::isfinite(diagonal)) ? (1.0 / diagonal) : 0.0;
}

[[nodiscard]] inline double evaluateSparseRowAction(const SparseVoronoiLinearSystem& linearSystem,
                                                    std::size_t cellIndex, const double* inputVector) noexcept {
    double sum = linearSystem.diagonalWeights[cellIndex] * inputVector[cellIndex];
    const std::uint8_t neighborCount = linearSystem.neighborCounts[cellIndex];
    if (neighborCount == 0U) {
        return sum;
    }
    const auto& row = linearSystem.offDiagonalRows[cellIndex];
    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        sum = std::fma(row.offDiagonalWeights[slot], inputVector[row.neighborCellIndices[slot]], sum);
    }
    return sum;
}

[[nodiscard]] inline auto evaluateSparseRowActionHighway(const SparseVoronoiLinearSystem& linearSystem,
                                                         std::size_t cellIndex, const double* inputVector) noexcept {
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::ScalableTag<double> doubleTag;
    const std::size_t laneCount = highway::Lanes(doubleTag);
    const auto* offDiagonalRows = linearSystem.offDiagonalRows.data();
    const auto* neighborCounts = linearSystem.neighborCounts.data();
    alignas(64) double laneProducts[16];
    for (std::size_t lane = 0U; lane < laneCount; ++lane) {
        const std::size_t index = cellIndex + lane;
        double sum = linearSystem.diagonalWeights[index] * inputVector[index];
        if (neighborCounts[index] != 0U) {
            const auto& row = offDiagonalRows[index];
            sum = std::fma(row.offDiagonalWeights[0U], inputVector[row.neighborCellIndices[0U]], sum);
            sum = std::fma(row.offDiagonalWeights[1U], inputVector[row.neighborCellIndices[1U]], sum);
            sum = std::fma(row.offDiagonalWeights[2U], inputVector[row.neighborCellIndices[2U]], sum);
            sum = std::fma(row.offDiagonalWeights[3U], inputVector[row.neighborCellIndices[3U]], sum);
            sum = std::fma(row.offDiagonalWeights[4U], inputVector[row.neighborCellIndices[4U]], sum);
            sum = std::fma(row.offDiagonalWeights[5U], inputVector[row.neighborCellIndices[5U]], sum);
        }
        laneProducts[lane] = sum;
    }
    return highway::Load(doubleTag, laneProducts);
}

inline void resizeSolverWorkspace(SparseVoronoiSolverWorkspace& workspace, std::size_t cellCount,
                                  std::size_t chunkCount) {
    workspace.inverseDiagonal.resize(cellCount);
    workspace.residual.resize(cellCount);
    workspace.shadowResidual.resize(cellCount);
    workspace.searchDirection.resize(cellCount);
    workspace.preconditionedDirection.resize(cellCount);
    workspace.matrixTimesDirection.resize(cellCount);
    workspace.intermediateResidual.resize(cellCount);
    workspace.preconditionedIntermediate.resize(cellCount);
    workspace.matrixTimesIntermediate.resize(cellCount);
    workspace.jacobiScratch.resize(cellCount);
    workspace.chunkPrimarySums.resize(chunkCount);
    workspace.chunkSecondarySums.resize(chunkCount);
}

[[nodiscard]] inline double prepareDiagonalAndRightHandSideNormSquared(const SparseVoronoiLinearSystem& linearSystem,
                                                                       SparseVoronoiSolverWorkspace& workspace,
                                                                       std::size_t chunkSize,
                                                                       core::WorkQueue* workQueue,
                                                                       bool copyRightHandSideToResidual) {
    const std::size_t cellCount = linearSystem.cellCount;
    const double* diagonalWeights = linearSystem.diagonalWeights.data();
    const double* rightHandSide = linearSystem.rightHandSide.data();
    double* inverseDiagonal = workspace.inverseDiagonal.data();
    double* residualData = workspace.residual.data();
    double* chunkPrimary = workspace.chunkPrimarySums.data();

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            namespace highway = hwy::HWY_NAMESPACE;
            const highway::ScalableTag<double> doubleTag;
            const std::size_t laneCount = highway::Lanes(doubleTag);
            const auto one = highway::Set(doubleTag, 1.0);
            const auto minimumMagnitude = highway::Set(doubleTag, minimumDiagonalMagnitude);
            world::CompensatedSum localNormSquared{};
            planetColumns::HighwayCompensatedAccumulator normAccumulator(doubleTag);
            std::size_t cellIndex = beginIndex;
            if (laneCount <= 16U) {
                for (; cellIndex + laneCount <= endIndex; cellIndex += laneCount) {
                    const auto diagonal = highway::LoadU(doubleTag, diagonalWeights + cellIndex);
                    const auto validMask = highway::And(highway::Gt(highway::Abs(diagonal), minimumMagnitude),
                                                        highway::IsFinite(diagonal));
                    const auto safeDiagonal = highway::IfThenElse(validMask, diagonal, one);
                    highway::StoreU(highway::IfThenElseZero(validMask, highway::Div(one, safeDiagonal)), doubleTag,
                                    inverseDiagonal + cellIndex);
                    const auto value = highway::LoadU(doubleTag, rightHandSide + cellIndex);
                    if (copyRightHandSideToResidual) {
                        highway::StoreU(value, doubleTag, residualData + cellIndex);
                    }
                    normAccumulator.accumulate(highway::Mul(value, value));
                }
                normAccumulator.flushInto(localNormSquared);
            }
            for (; cellIndex < endIndex; ++cellIndex) {
                inverseDiagonal[cellIndex] = computeSafeInverseDiagonal(diagonalWeights[cellIndex]);
                const double value = rightHandSide[cellIndex];
                if (copyRightHandSideToResidual) {
                    residualData[cellIndex] = value;
                }
                world::accumulate(localNormSquared, value * value);
            }
            chunkPrimary[chunkIndex] = world::combined(localNormSquared);
        });
    return planetColumns::sumDeterministicChunkTotals(workspace.chunkPrimarySums);
}

[[nodiscard]] inline double computeExactResidualNormSquared(const SparseVoronoiLinearSystem& linearSystem,
                                                            const std::vector<double>& solution,
                                                            SparseVoronoiSolverWorkspace& workspace,
                                                            std::size_t chunkSize, core::WorkQueue* workQueue) {
    const std::size_t cellCount = linearSystem.cellCount;
    const double* rightHandSide = linearSystem.rightHandSide.data();
    const double* solutionData = solution.data();
    double* residualData = workspace.residual.data();
    double* chunkPrimary = workspace.chunkPrimarySums.data();

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            namespace highway = hwy::HWY_NAMESPACE;
            const highway::ScalableTag<double> doubleTag;
            const std::size_t laneCount = highway::Lanes(doubleTag);
            world::CompensatedSum localNormSquared{};
            planetColumns::HighwayCompensatedAccumulator normAccumulator(doubleTag);
            std::size_t cellIndex = beginIndex;
            if (laneCount <= 16U) {
                for (; cellIndex + laneCount <= endIndex; cellIndex += laneCount) {
                    const auto action = evaluateSparseRowActionHighway(linearSystem, cellIndex, solutionData);
                    const auto value = highway::Sub(highway::LoadU(doubleTag, rightHandSide + cellIndex), action);
                    highway::StoreU(value, doubleTag, residualData + cellIndex);
                    normAccumulator.accumulate(highway::Mul(value, value));
                }
                normAccumulator.flushInto(localNormSquared);
            }
            for (; cellIndex < endIndex; ++cellIndex) {
                const double value =
                    rightHandSide[cellIndex] - evaluateSparseRowAction(linearSystem, cellIndex, solutionData);
                residualData[cellIndex] = value;
                world::accumulate(localNormSquared, value * value);
            }
            chunkPrimary[chunkIndex] = world::combined(localNormSquared);
        });
    return planetColumns::sumDeterministicChunkTotals(workspace.chunkPrimarySums);
}

inline void applyDampedJacobiSweep(const SparseVoronoiLinearSystem& linearSystem, std::vector<double>& solution,
                                   SparseVoronoiSolverWorkspace& workspace, std::size_t chunkSize,
                                   core::WorkQueue* workQueue) {
    const std::size_t cellCount = linearSystem.cellCount;
    const double* rightHandSide = linearSystem.rightHandSide.data();
    const double* inverseDiagonal = workspace.inverseDiagonal.data();
    const double* sourceData = solution.data();
    double* scratchData = workspace.jacobiScratch.data();

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            namespace highway = hwy::HWY_NAMESPACE;
            const highway::ScalableTag<double> doubleTag;
            const std::size_t laneCount = highway::Lanes(doubleTag);
            const auto damping = highway::Set(doubleTag, jacobiFallbackDampingFactor);
            std::size_t cellIndex = beginIndex;
            for (; cellIndex + laneCount <= endIndex; cellIndex += laneCount) {
                const auto action = evaluateSparseRowActionHighway(linearSystem, cellIndex, sourceData);
                const auto residualValue = highway::Sub(highway::LoadU(doubleTag, rightHandSide + cellIndex), action);
                const auto step = highway::Mul(
                    damping, highway::Mul(highway::LoadU(doubleTag, inverseDiagonal + cellIndex), residualValue));
                highway::StoreU(highway::Add(highway::LoadU(doubleTag, sourceData + cellIndex), step), doubleTag,
                                scratchData + cellIndex);
            }
            for (; cellIndex < endIndex; ++cellIndex) {
                const double residualValue =
                    rightHandSide[cellIndex] - evaluateSparseRowAction(linearSystem, cellIndex, sourceData);
                scratchData[cellIndex] =
                    sourceData[cellIndex] + jacobiFallbackDampingFactor * inverseDiagonal[cellIndex] * residualValue;
            }
        });
    solution.swap(workspace.jacobiScratch);
}

[[nodiscard]] inline double initializeBiConjugateRestart(SparseVoronoiSolverWorkspace& workspace, std::size_t cellCount,
                                                         std::size_t chunkSize, core::WorkQueue* workQueue) {
    const double* inverseDiagonal = workspace.inverseDiagonal.data();
    const double* residualData = workspace.residual.data();
    double* shadowData = workspace.shadowResidual.data();
    double* searchData = workspace.searchDirection.data();
    double* preconditionedDirection = workspace.preconditionedDirection.data();
    double* chunkPrimary = workspace.chunkPrimarySums.data();

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            namespace highway = hwy::HWY_NAMESPACE;
            const highway::ScalableTag<double> doubleTag;
            const std::size_t laneCount = highway::Lanes(doubleTag);
            world::CompensatedSum localDot{};
            planetColumns::HighwayCompensatedAccumulator dotAccumulator(doubleTag);
            std::size_t cellIndex = beginIndex;
            if (laneCount <= 16U) {
                for (; cellIndex + laneCount <= endIndex; cellIndex += laneCount) {
                    const auto value = highway::LoadU(doubleTag, residualData + cellIndex);
                    highway::StoreU(value, doubleTag, shadowData + cellIndex);
                    highway::StoreU(value, doubleTag, searchData + cellIndex);
                    highway::StoreU(highway::Mul(highway::LoadU(doubleTag, inverseDiagonal + cellIndex), value),
                                    doubleTag, preconditionedDirection + cellIndex);
                    dotAccumulator.accumulate(highway::Mul(value, value));
                }
                dotAccumulator.flushInto(localDot);
            }
            for (; cellIndex < endIndex; ++cellIndex) {
                const double value = residualData[cellIndex];
                shadowData[cellIndex] = value;
                searchData[cellIndex] = value;
                preconditionedDirection[cellIndex] = inverseDiagonal[cellIndex] * value;
                world::accumulate(localDot, value * value);
            }
            chunkPrimary[chunkIndex] = world::combined(localDot);
        });
    return planetColumns::sumDeterministicChunkTotals(workspace.chunkPrimarySums);
}

[[nodiscard]] inline double applyPreconditionedActionAndShadowDot(const SparseVoronoiLinearSystem& linearSystem,
                                                                  SparseVoronoiSolverWorkspace& workspace,
                                                                  std::size_t chunkSize, core::WorkQueue* workQueue) {
    const std::size_t cellCount = linearSystem.cellCount;
    const double* shadowData = workspace.shadowResidual.data();
    const double* preconditionedDirection = workspace.preconditionedDirection.data();
    double* matrixTimesDirection = workspace.matrixTimesDirection.data();
    double* chunkPrimary = workspace.chunkPrimarySums.data();

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            namespace highway = hwy::HWY_NAMESPACE;
            const highway::ScalableTag<double> doubleTag;
            const std::size_t laneCount = highway::Lanes(doubleTag);
            world::CompensatedSum localSigma{};
            planetColumns::HighwayCompensatedAccumulator sigmaAccumulator(doubleTag);
            std::size_t cellIndex = beginIndex;
            if (laneCount <= 16U) {
                for (; cellIndex + laneCount <= endIndex; cellIndex += laneCount) {
                    const auto product =
                        evaluateSparseRowActionHighway(linearSystem, cellIndex, preconditionedDirection);
                    highway::StoreU(product, doubleTag, matrixTimesDirection + cellIndex);
                    sigmaAccumulator.accumulate(
                        highway::Mul(highway::LoadU(doubleTag, shadowData + cellIndex), product));
                }
                sigmaAccumulator.flushInto(localSigma);
            }
            for (; cellIndex < endIndex; ++cellIndex) {
                const double product = evaluateSparseRowAction(linearSystem, cellIndex, preconditionedDirection);
                matrixTimesDirection[cellIndex] = product;
                world::accumulate(localSigma, shadowData[cellIndex] * product);
            }
            chunkPrimary[chunkIndex] = world::combined(localSigma);
        });
    return planetColumns::sumDeterministicChunkTotals(workspace.chunkPrimarySums);
}

inline void applyPreconditionedActionAndOmegaDots(const SparseVoronoiLinearSystem& linearSystem,
                                                  SparseVoronoiSolverWorkspace& workspace, std::size_t chunkSize,
                                                  core::WorkQueue* workQueue, double& omegaNumeratorOut,
                                                  double& omegaDenominatorOut) {
    const std::size_t cellCount = linearSystem.cellCount;
    const double* preconditionedIntermediate = workspace.preconditionedIntermediate.data();
    const double* intermediateResidual = workspace.intermediateResidual.data();
    double* matrixTimesIntermediate = workspace.matrixTimesIntermediate.data();
    double* chunkPrimary = workspace.chunkPrimarySums.data();
    double* chunkSecondary = workspace.chunkSecondarySums.data();

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            namespace highway = hwy::HWY_NAMESPACE;
            const highway::ScalableTag<double> doubleTag;
            const std::size_t laneCount = highway::Lanes(doubleTag);
            world::CompensatedSum localNumerator{};
            world::CompensatedSum localDenominator{};
            planetColumns::HighwayCompensatedAccumulator numeratorAccumulator(doubleTag);
            planetColumns::HighwayCompensatedAccumulator denominatorAccumulator(doubleTag);
            std::size_t cellIndex = beginIndex;
            if (laneCount <= 16U) {
                for (; cellIndex + laneCount <= endIndex; cellIndex += laneCount) {
                    const auto product =
                        evaluateSparseRowActionHighway(linearSystem, cellIndex, preconditionedIntermediate);
                    highway::StoreU(product, doubleTag, matrixTimesIntermediate + cellIndex);
                    numeratorAccumulator.accumulate(
                        highway::Mul(product, highway::LoadU(doubleTag, intermediateResidual + cellIndex)));
                    denominatorAccumulator.accumulate(highway::Mul(product, product));
                }
                numeratorAccumulator.flushInto(localNumerator);
                denominatorAccumulator.flushInto(localDenominator);
            }
            for (; cellIndex < endIndex; ++cellIndex) {
                const double product = evaluateSparseRowAction(linearSystem, cellIndex, preconditionedIntermediate);
                matrixTimesIntermediate[cellIndex] = product;
                world::accumulate(localNumerator, product * intermediateResidual[cellIndex]);
                world::accumulate(localDenominator, product * product);
            }
            chunkPrimary[chunkIndex] = world::combined(localNumerator);
            chunkSecondary[chunkIndex] = world::combined(localDenominator);
        });
    omegaNumeratorOut = planetColumns::sumDeterministicChunkTotals(workspace.chunkPrimarySums);
    omegaDenominatorOut = planetColumns::sumDeterministicChunkTotals(workspace.chunkSecondarySums);
}

// Verifies finite multigrid preconditioner output via parallel Highway SIMD hn::IsFinite; on any non-finite entry
// overwrites with diagonal Jacobi and returns false so the caller disables multigrid permanently for the solve.
[[nodiscard]] inline bool verifyFinitePreconditionerOrFallbackJacobi(std::span<const double> inputVector,
                                                                     std::span<const double> inverseDiagonal,
                                                                     std::span<double> outputVector,
                                                                     std::size_t chunkSize = 0U,
                                                                     core::WorkQueue* activeWorkQueue = nullptr) {
    const std::size_t cellCount = outputVector.size();
    const double* outputPointer = outputVector.data();
    const std::size_t effectiveChunkSize =
        chunkSize > 0U ? chunkSize : planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, effectiveChunkSize);
    planetColumns::DeterministicChunkBuffer<std::uint8_t> chunkFiniteBuffer(chunkCount, 1U);
    std::uint8_t* chunkFinite = chunkFiniteBuffer.data();
    core::WorkQueue* dispatchQueue = (cellCount >= 16384U) ? activeWorkQueue : nullptr;

    planetColumns::dispatchDeterministicChunks(
        cellCount, effectiveChunkSize, dispatchQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            namespace highway = hwy::HWY_NAMESPACE;
            const highway::ScalableTag<double> doubleTag;
            const std::size_t laneCount = highway::Lanes(doubleTag);
            std::size_t cellIndex = beginIndex;
            for (; cellIndex + laneCount <= endIndex; cellIndex += laneCount) {
                const auto values = highway::LoadU(doubleTag, outputPointer + cellIndex);
                if (!highway::AllTrue(doubleTag, highway::IsFinite(values))) {
                    chunkFinite[chunkIndex] = 0U;
                    return;
                }
            }
            for (; cellIndex < endIndex; ++cellIndex) {
                if (!std::isfinite(outputPointer[cellIndex])) {
                    chunkFinite[chunkIndex] = 0U;
                    return;
                }
            }
        });

    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        if (chunkFinite[chunkIndex] == 0U) {
            for (std::size_t fillIndex = 0U; fillIndex < cellCount; ++fillIndex) {
                outputVector[fillIndex] = inverseDiagonal[fillIndex] * inputVector[fillIndex];
            }
            return false;
        }
    }
    return true;
}

[[nodiscard]] inline double runPostSolveJacobiRecovery(const SparseVoronoiLinearSystem& linearSystem,
                                                       std::vector<double>& solution,
                                                       SparseVoronoiSolverWorkspace& workspace,
                                                       double rightHandSideNormSquared, double toleranceNormSquared,
                                                       std::uint32_t maximumIterations, std::size_t chunkSize,
                                                       core::WorkQueue* activeWorkQueue) {
    double trueResidualNormSquared =
        computeExactResidualNormSquared(linearSystem, solution, workspace, chunkSize, activeWorkQueue);
    if (!std::isfinite(trueResidualNormSquared) || trueResidualNormSquared > toleranceNormSquared) {
        if (!std::isfinite(trueResidualNormSquared)) {
            std::fill(solution.begin(), solution.end(), 0.0);
            trueResidualNormSquared = rightHandSideNormSquared;
        }
        const std::uint32_t fallbackSweeps = std::min<std::uint32_t>(maximumIterations, 128U);
        for (std::uint32_t sweep = 0U; sweep < fallbackSweeps && trueResidualNormSquared > toleranceNormSquared;
             ++sweep) {
            applyDampedJacobiSweep(linearSystem, solution, workspace, chunkSize, activeWorkQueue);
            trueResidualNormSquared =
                computeExactResidualNormSquared(linearSystem, solution, workspace, chunkSize, activeWorkQueue);
        }
    }
    return trueResidualNormSquared;
}

} // namespace derivean::simulation::columnClimate::detail
