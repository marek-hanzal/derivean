#include "mantle-convection/fn/SolveConvectionPressure.hpp"

#include "mantle-convection/fn/ColumnPressurePreconditioner.hpp"
#include "mantle-convection/fn/ReconstructConvectionFluxes.hpp"
#include "matter/fn/MaterialTotals.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <format>
#include <span>
#include <vector>

namespace derivean::simulation::mantleConvection {
namespace {

[[nodiscard]] double computeCompensatedInnerProduct(std::span<const double> leftVector,
                                                    std::span<const double> rightVector) noexcept {
    constexpr std::size_t blockLength = 64U;
    world::CompensatedSum totalSum{};
    const std::size_t count = leftVector.size();
    const double* left = leftVector.data();
    const double* right = rightVector.data();
    for (std::size_t blockBegin = 0U; blockBegin < count; blockBegin += blockLength) {
        const std::size_t blockEnd = std::min(blockBegin + blockLength, count);
        double blockSum = 0.0;
        for (std::size_t index = blockBegin; index < blockEnd; ++index) {
            blockSum += left[index] * right[index];
        }
        world::accumulate(totalSum, blockSum);
    }
    return world::combined(totalSum);
}

void multiplyPressureOperator(const ConvectionNetwork& network, std::span<const double> inputVector,
                              std::span<double> outputVector) noexcept {
    const std::size_t cellCount = network.cellCount;
    const auto* diagonals = network.diagonalEntries.data();
    const auto* rowOffsets = network.rowOffsets.data();
    const auto* neighbors = network.neighborCells.data();
    const auto* conductances = network.neighborConductances.data();
    const auto* input = inputVector.data();
    auto* output = outputVector.data();

    for (std::size_t row = 0U; row < cellCount; ++row) {
        double accumulator = diagonals[row] * input[row];
        const std::size_t rowBegin = rowOffsets[row];
        const std::size_t rowEnd = rowOffsets[row + 1U];
        for (std::size_t entry = rowBegin; entry < rowEnd; ++entry) {
            accumulator -= conductances[entry] * input[neighbors[entry]];
        }
        output[row] = accumulator;
    }
}

} // namespace

std::expected<PressureProjectionSummary, std::string> solveConvectionPressureProjection(
    ConvectionNetwork& network, const MantleConvectionConfiguration& configuration, std::stop_token cancellation,
    core::WorkQueue*) {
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
        return PressureProjectionSummary{};
    }

    auto preconditionerResult = factorColumnPressurePreconditioner(network);
    if (!preconditionerResult) {
        return std::unexpected(std::move(preconditionerResult.error()));
    }
    const ColumnPressurePreconditioner& preconditioner = *preconditionerResult;

    std::vector<double> residual = network.rightHandSideKilogramsPerSecond;
    std::vector<double> preconditionedResidual(cellCount, 0.0);
    applyColumnPressurePreconditioner(network, preconditioner, residual, preconditionedResidual);
    std::vector<double> searchDirection = preconditionedResidual;
    std::vector<double> operatorProduct(cellCount, 0.0);

    const double initialEnergyNorm = computeCompensatedInnerProduct(residual, preconditionedResidual);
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
        multiplyPressureOperator(network, searchDirection, operatorProduct);
        const double denominator = computeCompensatedInnerProduct(searchDirection, operatorProduct);
        if (!(denominator > 0.0) || !std::isfinite(denominator)) {
            return std::unexpected("Convection pressure projection encountered non-positive SPD curvature");
        }
        const double stepLength = currentEnergyNorm / denominator;
        if (!std::isfinite(stepLength)) {
            return std::unexpected("Convection pressure projection produced non-finite step length");
        }

        for (std::size_t row = 0U; row < cellCount; ++row) {
            dynamicPressurePascals[row] += stepLength * searchDirection[row];
            residual[row] -= stepLength * operatorProduct[row];
        }
        applyColumnPressurePreconditioner(network, preconditioner, residual, preconditionedResidual);
        completedIterations = iteration + 1U;

        const double nextEnergyNorm = computeCompensatedInnerProduct(residual, preconditionedResidual);
        if (!std::isfinite(nextEnergyNorm) || nextEnergyNorm < 0.0) {
            return std::unexpected("Convection pressure projection encountered invalid residual norm");
        }
        if (nextEnergyNorm <= targetEnergyNorm) {
            return reconstructDivergenceFreeFluxes(network, dynamicPressurePascals, completedIterations);
        }

        const double directionRatio = nextEnergyNorm / currentEnergyNorm;
        for (std::size_t row = 0U; row < cellCount; ++row) {
            searchDirection[row] = preconditionedResidual[row] + directionRatio * searchDirection[row];
        }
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
