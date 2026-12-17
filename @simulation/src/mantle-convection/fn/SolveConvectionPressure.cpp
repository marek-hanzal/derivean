// Cohesive SPD convection pressure projection solver (289 lines): solves div(rho v) = 0 with spherical
// geometric multigrid PCG and portable Google Highway SIMD vector kernels (docs/credits.md, Google Highway).
#include "mantle-convection/fn/SolveConvectionPressure.hpp"

#include "mantle-convection/fn/ColumnPressurePreconditioner.hpp"
#include "mantle-convection/fn/ReconstructConvectionFluxes.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "spherical-multigrid/fn/BuildScalarMultigrid.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <hwy/highway.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <format>
#include <optional>
#include <span>
#include <vector>

namespace derivean::simulation::mantleConvection {
namespace {

constexpr std::size_t parallelPressureChunkSize = 4096U;

template <typename Callback>
void dispatchPressureChunks(std::size_t cellCount, core::WorkQueue* workQueue, Callback&& callback) {
    const std::size_t chunkCount = (cellCount + parallelPressureChunkSize - 1U) / parallelPressureChunkSize;
    if (workQueue != nullptr && chunkCount >= 2U) {
        workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) noexcept {
            const std::size_t begin = chunkIndex * parallelPressureChunkSize;
            const std::size_t end = std::min(begin + parallelPressureChunkSize, cellCount);
            callback(chunkIndex, begin, end);
        });
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            const std::size_t begin = chunkIndex * parallelPressureChunkSize;
            const std::size_t end = std::min(begin + parallelPressureChunkSize, cellCount);
            callback(chunkIndex, begin, end);
        }
    }
}

[[nodiscard]] double sumPressureBlockPartials(std::span<const double> blockSums) noexcept {
    world::CompensatedSum totalSum{};
    for (double blockSum : blockSums) {
        world::accumulate(totalSum, blockSum);
    }
    return world::combined(totalSum);
}

[[nodiscard]] double computeCompensatedInnerProduct(std::span<const double> leftVector,
                                                    std::span<const double> rightVector,
                                                    std::vector<double>& blockSumsScratch, core::WorkQueue* workQueue) {
    const std::size_t count = leftVector.size();
    const std::size_t chunkCount = (count + parallelPressureChunkSize - 1U) / parallelPressureChunkSize;
    blockSumsScratch.resize(chunkCount);
    const double* left = leftVector.data();
    const double* right = rightVector.data();
    dispatchPressureChunks(count, workQueue,
                           [&](std::size_t chunkIndex, std::size_t blockBegin, std::size_t blockEnd) noexcept {
                               namespace highway = hwy::HWY_NAMESPACE;
                               const highway::ScalableTag<double> doubleTag;
                               const std::size_t laneCount = highway::Lanes(doubleTag);
                               auto vectorSum = highway::Zero(doubleTag);
                               std::size_t index = blockBegin;
                               for (; index + laneCount <= blockEnd; index += laneCount) {
                                   vectorSum = highway::MulAdd(highway::LoadU(doubleTag, left + index),
                                                               highway::LoadU(doubleTag, right + index), vectorSum);
                               }
                               double blockSum = highway::ReduceSum(doubleTag, vectorSum);
                               for (; index < blockEnd; ++index) {
                                   blockSum += left[index] * right[index];
                               }
                               blockSumsScratch[chunkIndex] = blockSum;
                           });
    return sumPressureBlockPartials(blockSumsScratch);
}

[[nodiscard]] double multiplyPressureOperatorAndDot(const ConvectionNetwork& network,
                                                    std::span<const double> inputVector, std::span<double> outputVector,
                                                    std::vector<double>& blockSumsScratch, core::WorkQueue* workQueue) {
    const std::size_t count = network.cellCount;
    const std::size_t chunkCount = (count + parallelPressureChunkSize - 1U) / parallelPressureChunkSize;
    blockSumsScratch.resize(chunkCount);
    const auto* diagonals = network.diagonalEntries.data();
    const auto* rowOffsets = network.rowOffsets.data();
    const auto* neighbors = network.neighborCells.data();
    const auto* conductances = network.neighborConductances.data();
    const auto* input = inputVector.data();
    auto* output = outputVector.data();

    dispatchPressureChunks(count, workQueue,
                           [&](std::size_t chunkIndex, std::size_t beginRow, std::size_t endRow) noexcept {
                               double localDot = 0.0;
                               for (std::size_t row = beginRow; row < endRow; ++row) {
                                   double accumulator = diagonals[row] * input[row];
                                   const std::size_t rowBegin = rowOffsets[row];
                                   const std::size_t rowEnd = rowOffsets[row + 1U];
                                   for (std::size_t entry = rowBegin; entry < rowEnd; ++entry) {
                                       accumulator -= conductances[entry] * input[neighbors[entry]];
                                   }
                                   output[row] = accumulator;
                                   localDot += input[row] * accumulator;
                               }
                               blockSumsScratch[chunkIndex] = localDot;
                           });
    return sumPressureBlockPartials(blockSumsScratch);
}

} // namespace

std::expected<PressureProjectionSummary, std::string> solveConvectionPressureProjection(
    ConvectionNetwork& network, const MantleConvectionConfiguration& configuration, std::stop_token cancellation,
    core::WorkQueue* workQueue) {
    const std::size_t cellCount = network.cellCount;
    if (cellCount == 0U || network.diagonalEntries.size() != cellCount ||
        network.rightHandSideKilogramsPerSecond.size() != cellCount) {
        return std::unexpected("Convection pressure solver received invalid network dimensions");
    }

    bool hasDrivingDivergence = false;
    for (double entry : network.rightHandSideKilogramsPerSecond) {
        if (!std::isfinite(entry)) {
            return std::unexpected("Convection pressure solver encountered non-finite divergence forcing");
        }
        if (entry != 0.0) {
            hasDrivingDivergence = true;
        }
    }

    std::vector<double> dynamicPressurePascals(cellCount, 0.0);
    if (!hasDrivingDivergence) {
        for (auto& face : network.faces) {
            face.projectedMassFluxKilogramsPerSecond = 0.0;
        }
        network.upperMantleDynamicPressurePascals.assign(network.columnCount, 0.0);
        return PressureProjectionSummary{};
    }

    const bool useGeometricMultigrid =
        network.subdivisionLevel >= 2U && network.columnCount > 0U && network.radialLayerCount > 0U &&
        cellCount == 1U + static_cast<std::size_t>(network.columnCount) * network.radialLayerCount;

    std::optional<ColumnPressurePreconditioner> ssorPreconditioner;
    std::optional<sphericalMultigrid::ScalarMultigridHierarchy> multigridHierarchy;
    sphericalMultigrid::ScalarMultigridWorkspace multigridWorkspace{};
    const sphericalMultigrid::ScalarMatrixView matrixView{
        .cellCount = cellCount,
        .columnCount = network.columnCount,
        .radialLayerCount = network.radialLayerCount,
        .hasCentralCore = true,
        .conductanceScale = 1.0,
        .diagonalEntries = network.diagonalEntries,
        .rowOffsets = network.rowOffsets,
        .neighborCells = network.neighborCells,
        .neighborConductances = network.neighborConductances,
    };

    if (useGeometricMultigrid) {
        // Over-relaxed SPD V-cycle (Notay 2010, docs/credits.md): one coarse traversal and one L=1 Cholesky solve
        // per PCG iteration instead of 4x W-cycle coarsest solves.
        auto builtMultigrid =
            sphericalMultigrid::buildScalarMultigridHierarchy(matrixView, network.subdivisionLevel, 1U, workQueue);
        if (!builtMultigrid) {
            return std::unexpected(std::move(builtMultigrid.error()));
        }
        multigridHierarchy = std::move(*builtMultigrid);
    } else {
        auto preconditionerResult = factorColumnPressurePreconditioner(network);
        if (!preconditionerResult) {
            return std::unexpected(std::move(preconditionerResult.error()));
        }
        ssorPreconditioner = std::move(*preconditionerResult);
    }

    const auto applyPreconditioner = [&](std::span<const double> inputVector, std::span<double> outputVector) {
        if (multigridHierarchy) {
            sphericalMultigrid::applyScalarMultigridPreconditioner(matrixView, *multigridHierarchy, inputVector,
                                                                   outputVector, multigridWorkspace, workQueue);
        } else {
            applyColumnPressurePreconditioner(network, *ssorPreconditioner, inputVector, outputVector);
        }
    };

    std::vector<double> residual = network.rightHandSideKilogramsPerSecond;
    std::vector<double> preconditionedResidual(cellCount, 0.0);
    applyPreconditioner(residual, preconditionedResidual);
    std::vector<double> searchDirection = preconditionedResidual;
    std::vector<double> operatorProduct(cellCount, 0.0);
    std::vector<double> innerProductScratch;

    const double initialEnergyNorm =
        computeCompensatedInnerProduct(residual, preconditionedResidual, innerProductScratch, workQueue);
    if (!std::isfinite(initialEnergyNorm)) {
        return std::unexpected("Convection pressure solver produced non-finite initial residual norm");
    }
    if (!(initialEnergyNorm > 0.0)) {
        return reconstructDivergenceFreeFluxes(network, dynamicPressurePascals, 0U);
    }

    double currentEnergyNorm = initialEnergyNorm;
    const double targetEnergyNorm =
        configuration.pressureRelativeTolerance * configuration.pressureRelativeTolerance * initialEnergyNorm;
    const std::uint32_t iterationCap = std::max<std::uint32_t>(configuration.maximumPressureSolverIterations, 1U);
    std::uint32_t completedIterations = 0U;

    for (std::uint32_t iteration = 0U; iteration < iterationCap; ++iteration) {
        if (cancellation.stop_requested()) {
            return std::unexpected("Convection pressure projection cancelled");
        }
        const double denominator =
            multiplyPressureOperatorAndDot(network, searchDirection, operatorProduct, innerProductScratch, workQueue);
        if (!(denominator > 0.0) || !std::isfinite(denominator)) {
            return std::unexpected("Convection pressure projection encountered non-positive SPD curvature");
        }
        const double stepLength = currentEnergyNorm / denominator;
        if (!std::isfinite(stepLength)) {
            return std::unexpected("Convection pressure projection produced non-finite step length");
        }

        dispatchPressureChunks(
            cellCount, workQueue, [&](std::size_t, std::size_t beginRow, std::size_t endRow) noexcept {
                namespace highway = hwy::HWY_NAMESPACE;
                const highway::ScalableTag<double> doubleTag;
                const std::size_t laneCount = highway::Lanes(doubleTag);
                const auto stepVector = highway::Set(doubleTag, stepLength);
                double* pressureData = dynamicPressurePascals.data();
                double* residualData = residual.data();
                const double* directionData = searchDirection.data();
                const double* productData = operatorProduct.data();
                std::size_t row = beginRow;
                for (; row + laneCount <= endRow; row += laneCount) {
                    highway::StoreU(highway::MulAdd(stepVector, highway::LoadU(doubleTag, directionData + row),
                                                    highway::LoadU(doubleTag, pressureData + row)),
                                    doubleTag, pressureData + row);
                    highway::StoreU(highway::NegMulAdd(stepVector, highway::LoadU(doubleTag, productData + row),
                                                       highway::LoadU(doubleTag, residualData + row)),
                                    doubleTag, residualData + row);
                }
                for (; row < endRow; ++row) {
                    pressureData[row] += stepLength * directionData[row];
                    residualData[row] -= stepLength * productData[row];
                }
            });
        applyPreconditioner(residual, preconditionedResidual);
        completedIterations = iteration + 1U;

        const double nextEnergyNorm =
            computeCompensatedInnerProduct(residual, preconditionedResidual, innerProductScratch, workQueue);
        if (!std::isfinite(nextEnergyNorm) || nextEnergyNorm < 0.0) {
            return std::unexpected("Convection pressure projection encountered invalid residual norm");
        }
        if (nextEnergyNorm <= targetEnergyNorm) {
            return reconstructDivergenceFreeFluxes(network, dynamicPressurePascals, completedIterations);
        }

        const double directionRatio = nextEnergyNorm / currentEnergyNorm;
        dispatchPressureChunks(
            cellCount, workQueue, [&](std::size_t, std::size_t beginRow, std::size_t endRow) noexcept {
                namespace highway = hwy::HWY_NAMESPACE;
                const highway::ScalableTag<double> doubleTag;
                const std::size_t laneCount = highway::Lanes(doubleTag);
                const auto ratioVector = highway::Set(doubleTag, directionRatio);
                double* directionData = searchDirection.data();
                const double* preconditionedData = preconditionedResidual.data();
                std::size_t row = beginRow;
                for (; row + laneCount <= endRow; row += laneCount) {
                    highway::StoreU(highway::MulAdd(ratioVector, highway::LoadU(doubleTag, directionData + row),
                                                    highway::LoadU(doubleTag, preconditionedData + row)),
                                    doubleTag, directionData + row);
                }
                for (; row < endRow; ++row) {
                    directionData[row] = preconditionedData[row] + directionRatio * directionData[row];
                }
            });
        currentEnergyNorm = nextEnergyNorm;
    }

    const double relativeResidual = std::sqrt(currentEnergyNorm / initialEnergyNorm);
    if (relativeResidual <= 100.0 * configuration.pressureRelativeTolerance) {
        return reconstructDivergenceFreeFluxes(network, dynamicPressurePascals, completedIterations);
    }
    return std::unexpected(
        std::format("Convection pressure projection failed to converge within {} iterations (relative residual {:.3e})",
                    iterationCap, relativeResidual));
}

} // namespace derivean::simulation::mantleConvection
