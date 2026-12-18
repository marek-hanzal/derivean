// Cohesive exact non-symmetric magma-ocean thermal linear solver (~365 lines): factors the strictly
// column-diagonally-dominant radial M-matrix (column tridiagonal + exact central-core 1x1 Schur complement) in a
// cancellation-free recurrence and drives right-preconditioned BiCGSTAB with exact 1T == NT bitwise determinism.
#include "thermal-evolution/fn/SolveMagmaOceanLinearSystem.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <format>

namespace derivean::simulation::thermalEvolution {
namespace {

constexpr std::size_t magmaOceanLinearCellChunkSize = 1024U;
constexpr std::size_t magmaOceanLinearColumnChunkSize = 256U;

template <typename Callback>
void dispatchCellChunks(std::size_t totalCells, core::WorkQueue* workQueue, Callback&& callback) {
    const std::size_t chunkCount = (totalCells + magmaOceanLinearCellChunkSize - 1U) / magmaOceanLinearCellChunkSize;
    if (workQueue != nullptr && chunkCount >= 2U) {
        workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) noexcept {
            const std::size_t beginCell = chunkIndex * magmaOceanLinearCellChunkSize;
            const std::size_t endCell = std::min(beginCell + magmaOceanLinearCellChunkSize, totalCells);
            callback(chunkIndex, beginCell, endCell);
        });
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            const std::size_t beginCell = chunkIndex * magmaOceanLinearCellChunkSize;
            const std::size_t endCell = std::min(beginCell + magmaOceanLinearCellChunkSize, totalCells);
            callback(chunkIndex, beginCell, endCell);
        }
    }
}

template <typename Callback>
void dispatchColumnChunks(std::size_t columnCount, core::WorkQueue* workQueue, Callback&& callback) {
    const std::size_t chunkCount =
        (columnCount + magmaOceanLinearColumnChunkSize - 1U) / magmaOceanLinearColumnChunkSize;
    if (workQueue != nullptr && chunkCount >= 2U) {
        workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) noexcept {
            const std::size_t beginColumn = chunkIndex * magmaOceanLinearColumnChunkSize;
            const std::size_t endColumn = std::min(beginColumn + magmaOceanLinearColumnChunkSize, columnCount);
            callback(beginColumn, endColumn);
        });
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            const std::size_t beginColumn = chunkIndex * magmaOceanLinearColumnChunkSize;
            const std::size_t endColumn = std::min(beginColumn + magmaOceanLinearColumnChunkSize, columnCount);
            callback(beginColumn, endColumn);
        }
    }
}

[[nodiscard]] double computeDeterministicDotProduct(std::span<const double> firstVector,
                                                    std::span<const double> secondVector,
                                                    std::vector<double>& dotBlockSums, core::WorkQueue* workQueue) {
    const std::size_t totalCells = firstVector.size();
    const std::size_t chunkCount = (totalCells + magmaOceanLinearCellChunkSize - 1U) / magmaOceanLinearCellChunkSize;
    dotBlockSums.resize(chunkCount);
    dispatchCellChunks(totalCells, workQueue,
                       [&](std::size_t chunkIndex, std::size_t beginCell, std::size_t endCell) noexcept {
                           world::CompensatedSum localSum{};
                           for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                               world::accumulate(localSum, firstVector[cellIndex] * secondVector[cellIndex]);
                           }
                           dotBlockSums[chunkIndex] = world::combined(localSum);
                       });
    world::CompensatedSum totalSum{};
    for (double partial : dotBlockSums) {
        world::accumulate(totalSum, partial);
    }
    return world::combined(totalSum);
}

void applyExactMagmaOceanJacobian(const ConductanceNetwork& network, std::span<const double> diagonalBaseTerms,
                                  std::span<const MagmaOceanInterfaceFlux> magmaOceanFluxes, double substepSeconds,
                                  std::span<const double> inputVector, std::span<double> outputVector,
                                  core::WorkQueue* workQueue) {
    const std::size_t totalCells = network.cellCount;
    const std::size_t columnCount = static_cast<std::size_t>(network.columnCount);
    const std::size_t radialLayerCount = static_cast<std::size_t>(network.radialLayerCount);

    dispatchCellChunks(totalCells, workQueue, [&](std::size_t, std::size_t beginCell, std::size_t endCell) noexcept {
        for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            const double inputValue = inputVector[cellIndex];
            const std::size_t rowBegin = network.rowOffsets[cellIndex];
            const std::size_t rowEnd = network.rowOffsets[cellIndex + 1U];
            double neighborSum = 0.0;
            for (std::size_t entry = rowBegin; entry < rowEnd; ++entry) {
                neighborSum += network.neighborConductancesWattsPerKelvin[entry] *
                               inputVector[network.neighborCells[entry]];
            }
            double rowResult =
                (diagonalBaseTerms[cellIndex] + substepSeconds * network.diagonalConductanceSumsWattsPerKelvin[cellIndex]) *
                    inputValue -
                substepSeconds * neighborSum;
            if (cellIndex == 0U) {
                world::CompensatedSum coreFluxDelta{};
                for (std::size_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
                    const auto& flux = magmaOceanFluxes[columnIndex * radialLayerCount];
                    if (flux.lowerTemperatureSlopeWattsPerKelvin > 0.0 ||
                        flux.upperTemperatureSlopeWattsPerKelvin > 0.0) {
                        const std::size_t upperCell = 1U + columnIndex * radialLayerCount;
                        world::accumulate(coreFluxDelta,
                                          flux.lowerTemperatureSlopeWattsPerKelvin * inputValue -
                                              flux.upperTemperatureSlopeWattsPerKelvin * inputVector[upperCell]);
                    }
                }
                rowResult += substepSeconds * world::combined(coreFluxDelta);
            } else {
                const std::size_t zeroBased = cellIndex - 1U;
                const std::size_t columnIndex = zeroBased / radialLayerCount;
                const std::size_t layerIndex = zeroBased % radialLayerCount;
                const std::size_t lowerSlot = columnIndex * radialLayerCount + layerIndex;
                const auto& incomingFlux = magmaOceanFluxes[lowerSlot];
                if (incomingFlux.lowerTemperatureSlopeWattsPerKelvin > 0.0 ||
                    incomingFlux.upperTemperatureSlopeWattsPerKelvin > 0.0) {
                    const std::size_t lowerCell = (layerIndex == 0U) ? 0U : (cellIndex - 1U);
                    rowResult += substepSeconds * (incomingFlux.upperTemperatureSlopeWattsPerKelvin * inputValue -
                                                   incomingFlux.lowerTemperatureSlopeWattsPerKelvin *
                                                       inputVector[lowerCell]);
                }
                if (layerIndex + 1U < radialLayerCount) {
                    const auto& outgoingFlux = magmaOceanFluxes[lowerSlot + 1U];
                    if (outgoingFlux.lowerTemperatureSlopeWattsPerKelvin > 0.0 ||
                        outgoingFlux.upperTemperatureSlopeWattsPerKelvin > 0.0) {
                        const std::size_t upperCell = cellIndex + 1U;
                        rowResult += substepSeconds * (outgoingFlux.lowerTemperatureSlopeWattsPerKelvin * inputValue -
                                                       outgoingFlux.upperTemperatureSlopeWattsPerKelvin *
                                                           inputVector[upperCell]);
                    }
                }
            }
            outputVector[cellIndex] = rowResult;
        }
    });
}

void applyColumnTridiagonalPreconditioner(std::size_t columnCount, std::size_t radialLayerCount,
                                          double inverseCoreSchurDiagonal,
                                          const MagmaOceanLinearSolverWorkspace& workspace,
                                          std::span<const double> inputVector, std::vector<double>& reducedBuffer,
                                          std::vector<double>& coreRightHandSides, std::span<double> outputVector,
                                          core::WorkQueue* workQueue) {
    dispatchColumnChunks(columnCount, workQueue, [&](std::size_t beginColumn, std::size_t endColumn) noexcept {
        for (std::size_t columnIndex = beginColumn; columnIndex < endColumn; ++columnIndex) {
            const std::size_t columnOffset = columnIndex * radialLayerCount;
            const std::size_t topLayer = radialLayerCount - 1U;
            reducedBuffer[columnOffset + topLayer] = inputVector[1U + columnOffset + topLayer];
            for (std::size_t reverseIndex = topLayer; reverseIndex > 0U; --reverseIndex) {
                const std::size_t layerIndex = reverseIndex - 1U;
                const std::size_t slot = columnOffset + layerIndex;
                reducedBuffer[slot] = inputVector[1U + slot] +
                                      workspace.columnUpperMultipliers[slot] * reducedBuffer[slot + 1U];
            }
            coreRightHandSides[columnIndex] = workspace.columnCoreMultipliers[columnIndex] * reducedBuffer[columnOffset];
        }
    });

    world::CompensatedSum coreRightHandSideSum{};
    world::accumulate(coreRightHandSideSum, inputVector[0]);
    for (std::size_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        world::accumulate(coreRightHandSideSum, coreRightHandSides[columnIndex]);
    }
    const double coreSolution = world::combined(coreRightHandSideSum) * inverseCoreSchurDiagonal;
    outputVector[0] = coreSolution;

    dispatchColumnChunks(columnCount, workQueue, [&](std::size_t beginColumn, std::size_t endColumn) noexcept {
        for (std::size_t columnIndex = beginColumn; columnIndex < endColumn; ++columnIndex) {
            const std::size_t columnOffset = columnIndex * radialLayerCount;
            double lowerSolution = coreSolution;
            for (std::size_t layerIndex = 0U; layerIndex < radialLayerCount; ++layerIndex) {
                const std::size_t slot = columnOffset + layerIndex;
                const double cellSolution =
                    (reducedBuffer[slot] + workspace.columnLowerCouplings[slot] * lowerSolution) *
                    workspace.columnInversePivots[slot];
                outputVector[1U + slot] = cellSolution;
                lowerSolution = cellSolution;
            }
        }
    });
}

} // namespace

std::expected<void, std::string> solveMagmaOceanLinearThermalSystem(
    const ConductanceNetwork& network, std::span<const double> diagonalBaseTerms,
    std::span<const MagmaOceanInterfaceFlux> magmaOceanFluxes, double substepSeconds,
    std::span<const double> rightHandSide, double relativeTolerance, std::uint32_t maximumIterations,
    MagmaOceanLinearSolverWorkspace& workspace, std::vector<double>& solutionOut, std::uint32_t& iterationsOut,
    core::WorkQueue* workQueue) {
    const std::size_t totalCells = network.cellCount;
    const std::size_t columnCount = static_cast<std::size_t>(network.columnCount);
    const std::size_t radialLayerCount = static_cast<std::size_t>(network.radialLayerCount);
    const std::size_t radialSlotCount = columnCount * radialLayerCount;
    if (totalCells == 0U || columnCount == 0U || radialLayerCount == 0U ||
        totalCells != 1U + radialSlotCount || diagonalBaseTerms.size() != totalCells ||
        rightHandSide.size() != totalCells || magmaOceanFluxes.size() != radialSlotCount ||
        !(substepSeconds >= 0.0) || !std::isfinite(substepSeconds)) {
        return std::unexpected("Magma-ocean linear thermal solver received invalid system dimensions");
    }

    solutionOut.assign(totalCells, 0.0);
    iterationsOut = 0U;

    const double rightHandSideNormSquared =
        computeDeterministicDotProduct(rightHandSide, rightHandSide, workspace.dotBlockSums, workQueue);
    if (!std::isfinite(rightHandSideNormSquared)) {
        return std::unexpected("Magma-ocean linear thermal solver encountered non-finite right-hand side");
    }
    if (rightHandSideNormSquared == 0.0) {
        return {};
    }

    workspace.columnLowerCouplings.resize(radialSlotCount);
    workspace.columnUpperMultipliers.resize(radialSlotCount);
    workspace.columnInversePivots.resize(radialSlotCount);
    workspace.columnCoreMultipliers.resize(columnCount);
    workspace.columnSchurDiagonals.resize(columnCount);
    workspace.columnReducedCoreRightHandSides.resize(columnCount);
    workspace.columnReducedRightHandSides.resize(radialSlotCount);

    std::atomic<std::size_t> firstInvalidCell{totalCells};
    if (!(diagonalBaseTerms[0] > 0.0) || !std::isfinite(diagonalBaseTerms[0])) {
        firstInvalidCell.store(0U, std::memory_order_relaxed);
    }

    dispatchColumnChunks(columnCount, workQueue, [&](std::size_t beginColumn, std::size_t endColumn) noexcept {
        for (std::size_t columnIndex = beginColumn; columnIndex < endColumn; ++columnIndex) {
            if (firstInvalidCell.load(std::memory_order_relaxed) < totalCells) {
                return;
            }
            const std::size_t columnOffset = columnIndex * radialLayerCount;
            double nextLowerCoupling = 0.0;
            double nextUpperCoupling = 0.0;
            double nextRemainder = 0.0;
            double nextPivot = 1.0;

            for (std::size_t reverseIndex = radialLayerCount; reverseIndex > 0U; --reverseIndex) {
                const std::size_t layerIndex = reverseIndex - 1U;
                const std::size_t slot = columnOffset + layerIndex;
                const std::size_t cellIndex = 1U + slot;
                const std::size_t lowerNeighbor = (layerIndex == 0U) ? 0U : (cellIndex - 1U);
                const std::size_t upperNeighbor = (layerIndex + 1U < radialLayerCount) ? (cellIndex + 1U) : totalCells;

                double radialDownConductance = 0.0;
                double horizontalConductanceSum = 0.0;
                const std::size_t rowBegin = network.rowOffsets[cellIndex];
                const std::size_t rowEnd = network.rowOffsets[cellIndex + 1U];
                for (std::size_t entry = rowBegin; entry < rowEnd; ++entry) {
                    const std::uint32_t neighborCell = network.neighborCells[entry];
                    const double conductance = network.neighborConductancesWattsPerKelvin[entry];
                    if (neighborCell == lowerNeighbor) {
                        radialDownConductance = conductance;
                    } else if (neighborCell != upperNeighbor) {
                        horizontalConductanceSum += conductance;
                    }
                }

                const auto& incomingFlux = magmaOceanFluxes[slot];
                const double lowerCoupling =
                    substepSeconds * (radialDownConductance + incomingFlux.lowerTemperatureSlopeWattsPerKelvin);
                const double upperCoupling =
                    substepSeconds * (radialDownConductance + incomingFlux.upperTemperatureSlopeWattsPerKelvin);
                const double localDiagonal = diagonalBaseTerms[cellIndex] + substepSeconds * horizontalConductanceSum;
                if (!(localDiagonal > 0.0) || !std::isfinite(localDiagonal)) {
                    firstInvalidCell.store(cellIndex, std::memory_order_relaxed);
                    return;
                }

                // Exact cancellation-free M-matrix elimination: remainder_k = localDiagonal_k + a_{k+1} * (rem_{k+1} / d_{k+1}).
                const double remainder =
                    (layerIndex + 1U < radialLayerCount)
                        ? (localDiagonal + nextLowerCoupling * (nextRemainder / nextPivot))
                        : localDiagonal;
                const double pivot = remainder + upperCoupling;
                if (!(pivot > 0.0) || !std::isfinite(pivot)) {
                    firstInvalidCell.store(cellIndex, std::memory_order_relaxed);
                    return;
                }

                workspace.columnLowerCouplings[slot] = lowerCoupling;
                workspace.columnUpperMultipliers[slot] =
                    (layerIndex + 1U < radialLayerCount) ? (nextUpperCoupling / nextPivot) : 0.0;
                workspace.columnInversePivots[slot] = 1.0 / pivot;

                nextLowerCoupling = lowerCoupling;
                nextUpperCoupling = upperCoupling;
                nextRemainder = remainder;
                nextPivot = pivot;
            }

            workspace.columnSchurDiagonals[columnIndex] = nextLowerCoupling * (nextRemainder / nextPivot);
            workspace.columnCoreMultipliers[columnIndex] = nextUpperCoupling / nextPivot;
        }
    });

    if (const std::size_t invalidCell = firstInvalidCell.load(std::memory_order_relaxed); invalidCell < totalCells) {
        return std::unexpected(std::format(
            "Magma-ocean linear thermal solver encountered invalid diagonal at cell {}", invalidCell));
    }

    world::CompensatedSum coreSchurDiagonalSum{};
    world::accumulate(coreSchurDiagonalSum, diagonalBaseTerms[0]);
    for (std::size_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        world::accumulate(coreSchurDiagonalSum, workspace.columnSchurDiagonals[columnIndex]);
    }
    const double coreSchurDiagonal = world::combined(coreSchurDiagonalSum);
    if (!(coreSchurDiagonal > 0.0) || !std::isfinite(coreSchurDiagonal)) {
        return std::unexpected("Magma-ocean linear thermal solver encountered invalid central-core Schur pivot");
    }
    const double inverseCoreSchurDiagonal = 1.0 / coreSchurDiagonal;

    workspace.residual.assign(rightHandSide.begin(), rightHandSide.end());
    workspace.shadowResidual.assign(rightHandSide.begin(), rightHandSide.end());
    workspace.searchDirection.assign(totalCells, 0.0);
    workspace.preconditionedSearchDirection.resize(totalCells);
    workspace.matrixTimesDirection.assign(totalCells, 0.0);
    workspace.intermediateResidual.resize(totalCells);
    workspace.preconditionedIntermediateResidual.resize(totalCells);
    workspace.matrixTimesIntermediate.resize(totalCells);

    const double targetResidualNormSquared =
        relativeTolerance * relativeTolerance * rightHandSideNormSquared;
    const std::uint32_t iterationLimit = std::max<std::uint32_t>(maximumIterations, 1U);

    double previousRho = 1.0;
    double stepAlpha = 1.0;
    double stabilizationOmega = 1.0;
    double latestResidualNormSquared = rightHandSideNormSquared;

    for (std::uint32_t iteration = 0U; iteration < iterationLimit; ++iteration) {
        double currentRho = computeDeterministicDotProduct(workspace.shadowResidual, workspace.residual,
                                                           workspace.dotBlockSums, workQueue);
        const bool breakdownDetected = !std::isfinite(currentRho) ||
                                       std::abs(currentRho) <= 1.0e-300 * rightHandSideNormSquared ||
                                       std::abs(stabilizationOmega) <= 1.0e-300;
        if (iteration == 0U || breakdownDetected) {
            if (iteration > 0U) {
                std::copy(workspace.residual.begin(), workspace.residual.end(), workspace.shadowResidual.begin());
                currentRho = latestResidualNormSquared;
                if (!(currentRho > 0.0)) {
                    iterationsOut = iteration;
                    return {};
                }
            }
            std::copy(workspace.residual.begin(), workspace.residual.end(), workspace.searchDirection.begin());
        } else {
            const double directionBeta = (currentRho / previousRho) * (stepAlpha / stabilizationOmega);
            dispatchCellChunks(totalCells, workQueue, [&](std::size_t, std::size_t beginCell, std::size_t endCell) noexcept {
                for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                    workspace.searchDirection[cellIndex] =
                        workspace.residual[cellIndex] +
                        directionBeta * (workspace.searchDirection[cellIndex] -
                                         stabilizationOmega * workspace.matrixTimesDirection[cellIndex]);
                }
            });
        }

        applyColumnTridiagonalPreconditioner(columnCount, radialLayerCount, inverseCoreSchurDiagonal, workspace,
                                             workspace.searchDirection, workspace.columnReducedRightHandSides,
                                             workspace.columnReducedCoreRightHandSides,
                                             workspace.preconditionedSearchDirection, workQueue);
        applyExactMagmaOceanJacobian(network, diagonalBaseTerms, magmaOceanFluxes, substepSeconds,
                                     workspace.preconditionedSearchDirection, workspace.matrixTimesDirection, workQueue);

        const double shadowDotMatrixDirection = computeDeterministicDotProduct(
            workspace.shadowResidual, workspace.matrixTimesDirection, workspace.dotBlockSums, workQueue);
        if (!std::isfinite(shadowDotMatrixDirection) || std::abs(shadowDotMatrixDirection) <= 1.0e-300) {
            break;
        }
        stepAlpha = currentRho / shadowDotMatrixDirection;

        dispatchCellChunks(totalCells, workQueue, [&](std::size_t, std::size_t beginCell, std::size_t endCell) noexcept {
            for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                workspace.intermediateResidual[cellIndex] =
                    workspace.residual[cellIndex] - stepAlpha * workspace.matrixTimesDirection[cellIndex];
            }
        });

        const double intermediateNormSquared = computeDeterministicDotProduct(
            workspace.intermediateResidual, workspace.intermediateResidual, workspace.dotBlockSums, workQueue);
        iterationsOut = iteration + 1U;
        if (std::isfinite(intermediateNormSquared) && intermediateNormSquared <= targetResidualNormSquared) {
            dispatchCellChunks(totalCells, workQueue,
                               [&](std::size_t, std::size_t beginCell, std::size_t endCell) noexcept {
                                   for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                                       solutionOut[cellIndex] +=
                                           stepAlpha * workspace.preconditionedSearchDirection[cellIndex];
                                   }
                               });
            return {};
        }

        applyColumnTridiagonalPreconditioner(columnCount, radialLayerCount, inverseCoreSchurDiagonal, workspace,
                                             workspace.intermediateResidual, workspace.columnReducedRightHandSides,
                                             workspace.columnReducedCoreRightHandSides,
                                             workspace.preconditionedIntermediateResidual, workQueue);
        applyExactMagmaOceanJacobian(network, diagonalBaseTerms, magmaOceanFluxes, substepSeconds,
                                     workspace.preconditionedIntermediateResidual, workspace.matrixTimesIntermediate,
                                     workQueue);

        const double matrixIntermediateDotSelf = computeDeterministicDotProduct(
            workspace.matrixTimesIntermediate, workspace.matrixTimesIntermediate, workspace.dotBlockSums, workQueue);
        const double matrixIntermediateDotResidual = computeDeterministicDotProduct(
            workspace.matrixTimesIntermediate, workspace.intermediateResidual, workspace.dotBlockSums, workQueue);
        stabilizationOmega = (matrixIntermediateDotSelf > 1.0e-300)
                                 ? (matrixIntermediateDotResidual / matrixIntermediateDotSelf)
                                 : 0.0;

        dispatchCellChunks(totalCells, workQueue, [&](std::size_t, std::size_t beginCell, std::size_t endCell) noexcept {
            for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                solutionOut[cellIndex] += stepAlpha * workspace.preconditionedSearchDirection[cellIndex] +
                                          stabilizationOmega * workspace.preconditionedIntermediateResidual[cellIndex];
                workspace.residual[cellIndex] =
                    workspace.intermediateResidual[cellIndex] -
                    stabilizationOmega * workspace.matrixTimesIntermediate[cellIndex];
            }
        });

        latestResidualNormSquared =
            computeDeterministicDotProduct(workspace.residual, workspace.residual, workspace.dotBlockSums, workQueue);
        if (!std::isfinite(latestResidualNormSquared)) {
            return std::unexpected("Magma-ocean linear thermal solver produced non-finite residual");
        }
        if (latestResidualNormSquared <= targetResidualNormSquared) {
            return {};
        }
        previousRho = currentRho;
    }

    const double finalRelativeResidual = std::sqrt(latestResidualNormSquared / rightHandSideNormSquared);
    if (std::isfinite(finalRelativeResidual) && finalRelativeResidual <= 10.0 * relativeTolerance) {
        return {};
    }
    return std::unexpected(std::format(
        "Magma-ocean linear thermal BiCGSTAB failed to converge within {} iterations (relative residual {:.3e})",
        iterationLimit, finalRelativeResidual));
}

} // namespace derivean::simulation::thermalEvolution
