#include "thermal-evolution/fn/SolveLinearThermalSystem.hpp"

#include "matter/fn/MaterialTotals.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <format>

namespace derivean::simulation::thermalEvolution {
namespace {

[[nodiscard]] double compensatedDotProduct(std::span<const double> first, std::span<const double> second) noexcept {
    world::CompensatedSum total{};
    const std::size_t count = first.size();
    for (std::size_t index = 0U; index < count; ++index) {
        world::accumulate(total, first[index] * second[index]);
    }
    return world::combined(total);
}

void applyThermalSystemMatrix(const ConductanceNetwork& network, std::span<const double> diagonalBaseTerms,
                              double substepSeconds, std::span<const double> inputVector,
                              std::span<double> outputVector) noexcept {
    const std::size_t totalCells = network.cellCount;
    for (std::size_t row = 0U; row < totalCells; ++row) {
        const double diagonal =
            diagonalBaseTerms[row] + substepSeconds * network.diagonalConductanceSumsWattsPerKelvin[row];
        double rowSum = diagonal * inputVector[row];
        const std::size_t begin = network.rowOffsets[row];
        const std::size_t end = network.rowOffsets[row + 1U];
        for (std::size_t entry = begin; entry < end; ++entry) {
            rowSum -= substepSeconds * network.neighborConductancesWattsPerKelvin[entry] *
                      inputVector[network.neighborCells[entry]];
        }
        outputVector[row] = rowSum;
    }
}

} // namespace

std::expected<void, std::string> solveLinearThermalSystem(
    const ConductanceNetwork& network, std::span<const double> diagonalBaseTerms, double substepSeconds,
    std::span<const double> rightHandSide, double relativeTolerance, std::uint32_t maximumIterations,
    LinearSolverWorkspace& workspace, std::vector<double>& solutionOut, std::uint32_t& iterationsOut) {
    const std::size_t totalCells = network.cellCount;
    if (totalCells == 0U || diagonalBaseTerms.size() != totalCells || rightHandSide.size() != totalCells ||
        !(substepSeconds >= 0.0) || !std::isfinite(substepSeconds)) {
        return std::unexpected("Linear thermal solver received invalid system dimensions or substep duration");
    }

    solutionOut.assign(totalCells, 0.0);
    iterationsOut = 0U;

    workspace.inverseDiagonal.resize(totalCells);
    workspace.residual.resize(totalCells);
    workspace.preconditionedResidual.resize(totalCells);
    workspace.searchDirection.resize(totalCells);
    workspace.matrixProduct.resize(totalCells);

    bool hasNonZeroRightHandSide = false;
    for (std::size_t row = 0U; row < totalCells; ++row) {
        const double diagonal =
            diagonalBaseTerms[row] + substepSeconds * network.diagonalConductanceSumsWattsPerKelvin[row];
        if (!(diagonal > 0.0) || !std::isfinite(diagonal) || !std::isfinite(rightHandSide[row])) {
            return std::unexpected(
                std::format("Linear thermal solver encountered invalid diagonal or right-hand side at cell {}", row));
        }
        workspace.inverseDiagonal[row] = 1.0 / diagonal;
        workspace.residual[row] = rightHandSide[row];
        workspace.preconditionedResidual[row] = workspace.inverseDiagonal[row] * workspace.residual[row];
        workspace.searchDirection[row] = workspace.preconditionedResidual[row];
        if (rightHandSide[row] != 0.0) {
            hasNonZeroRightHandSide = true;
        }
    }

    if (!hasNonZeroRightHandSide) {
        return {};
    }

    // Fast path when there are zero active conduction links: exact diagonal solve in O(N).
    if (network.edges.empty() || substepSeconds == 0.0) {
        solutionOut = workspace.preconditionedResidual;
        iterationsOut = 1U;
        return {};
    }

    // Use the Jacobi-preconditioned inner product r^T M^{-1} r so large central-core cells and small
    // surface cells are balanced consistently by their heat capacity + radiation diagonal scales.
    const double initialPreconditionedNormSquared =
        compensatedDotProduct(workspace.residual, workspace.preconditionedResidual);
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
        applyThermalSystemMatrix(network, diagonalBaseTerms, substepSeconds, workspace.searchDirection,
                                 workspace.matrixProduct);
        const double curvature = compensatedDotProduct(workspace.searchDirection, workspace.matrixProduct);
        if (!(curvature > 0.0) || !std::isfinite(curvature)) {
            return std::unexpected("Linear thermal solver encountered non-positive SPD curvature");
        }
        const double stepAlpha = residualPreconditionedDot / curvature;
        if (!std::isfinite(stepAlpha)) {
            return std::unexpected("Linear thermal solver produced non-finite step size");
        }

        for (std::size_t row = 0U; row < totalCells; ++row) {
            solutionOut[row] += stepAlpha * workspace.searchDirection[row];
            workspace.residual[row] -= stepAlpha * workspace.matrixProduct[row];
            workspace.preconditionedResidual[row] = workspace.inverseDiagonal[row] * workspace.residual[row];
        }
        iterationsOut = iteration + 1U;

        const double nextResidualPreconditionedDot =
            compensatedDotProduct(workspace.residual, workspace.preconditionedResidual);
        if (!std::isfinite(nextResidualPreconditionedDot) || nextResidualPreconditionedDot < 0.0) {
            return std::unexpected("Linear thermal solver encountered invalid preconditioned residual norm");
        }
        if (nextResidualPreconditionedDot <= targetPreconditionedNormSquared) {
            return {};
        }

        const double beta = nextResidualPreconditionedDot / residualPreconditionedDot;
        for (std::size_t row = 0U; row < totalCells; ++row) {
            workspace.searchDirection[row] =
                workspace.preconditionedResidual[row] + beta * workspace.searchDirection[row];
        }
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
