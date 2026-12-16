// Cohesive implicit backward-Euler Bingham topographic spreading solver (~305 lines): active-set SPD M-matrix
// formulation solved via spherical geometric multigrid PCG with exact conservative edge-volume output and 1T == NT
// bitwise determinism.
#include "crustal-tectonics/fn/SolveImplicitCrustalSpreading.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "spherical-multigrid/fn/BuildScalarMultigrid.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <vector>

namespace derivean::simulation::crustalTectonics {
namespace {

constexpr std::uint32_t maximumActiveSetIterations = 6U;
constexpr std::uint32_t maximumLinearSolverIterations = 96U;
constexpr double linearSolverRelativeTolerance = 1.0e-10;

[[nodiscard]] double computeCompensatedDotProduct(std::span<const double> left,
                                                  std::span<const double> right) noexcept {
    world::CompensatedSum sum{};
    for (std::size_t index = 0U; index < left.size(); ++index) {
        world::accumulate(sum, left[index] * right[index]);
    }
    return world::combined(sum);
}

void multiplySymmetricMatrix(const sphericalMultigrid::ScalarMatrixView& matrix, std::span<const double> input,
                             std::span<double> output) noexcept {
    const std::size_t rowCount = matrix.cellCount;
    const double* diagonals = matrix.diagonalEntries.data();
    const std::size_t* rowOffsets = matrix.rowOffsets.data();
    const std::uint32_t* neighbors = matrix.neighborCells.data();
    const double* conductances = matrix.neighborConductances.data();
    const double* inputData = input.data();
    double* outputData = output.data();
    for (std::size_t row = 0U; row < rowCount; ++row) {
        double value = diagonals[row] * inputData[row];
        const std::size_t begin = rowOffsets[row];
        const std::size_t end = rowOffsets[row + 1U];
        for (std::size_t slot = begin; slot < end; ++slot) {
            value -= conductances[slot] * inputData[neighbors[slot]];
        }
        outputData[row] = value;
    }
}

void solveSpdLinearSystem(const sphericalMultigrid::ScalarMatrixView& matrixView, std::uint32_t subdivisionLevel,
                          std::span<const double> rightHandSide, std::span<double> solutionInOut) {
    const std::size_t columnCount = matrixView.cellCount;
    std::vector<double> residual(columnCount, 0.0);
    std::vector<double> preconditioned(columnCount, 0.0);
    std::vector<double> searchDirection(columnCount, 0.0);
    std::vector<double> matrixProduct(columnCount, 0.0);

    multiplySymmetricMatrix(matrixView, solutionInOut, matrixProduct);
    for (std::size_t index = 0U; index < columnCount; ++index) {
        residual[index] = rightHandSide[index] - matrixProduct[index];
    }

    const double rightHandSideNorm =
        std::sqrt(std::max(0.0, computeCompensatedDotProduct(rightHandSide, rightHandSide)));
    const double initialResidualNorm = std::sqrt(std::max(0.0, computeCompensatedDotProduct(residual, residual)));
    if (!(rightHandSideNorm > 0.0) || initialResidualNorm <= linearSolverRelativeTolerance * rightHandSideNorm) {
        return;
    }

    std::optional<sphericalMultigrid::ScalarMultigridHierarchy> multigridHierarchy;
    sphericalMultigrid::ScalarMultigridWorkspace workspace{};
    if (subdivisionLevel >= 2U) {
        auto builtHierarchy =
            sphericalMultigrid::buildScalarMultigridHierarchy(matrixView, subdivisionLevel, 1U, nullptr);
        if (builtHierarchy) {
            multigridHierarchy = std::move(*builtHierarchy);
        }
    }

    const auto applyPreconditioner = [&](std::span<const double> input, std::span<double> output) {
        if (multigridHierarchy) {
            sphericalMultigrid::applyScalarMultigridPreconditioner(matrixView, *multigridHierarchy, input, output,
                                                                   workspace, nullptr);
            return;
        }
        for (std::size_t index = 0U; index < columnCount; ++index) {
            const double diagonal = matrixView.diagonalEntries[index];
            output[index] = diagonal > 0.0 ? (input[index] / diagonal) : 0.0;
        }
    };

    applyPreconditioner(residual, preconditioned);
    searchDirection = preconditioned;
    double residualDotPreconditioned = computeCompensatedDotProduct(residual, preconditioned);
    const double targetNorm = linearSolverRelativeTolerance * rightHandSideNorm;

    for (std::uint32_t iteration = 0U; iteration < maximumLinearSolverIterations; ++iteration) {
        if (!(residualDotPreconditioned > 0.0) || !std::isfinite(residualDotPreconditioned)) {
            break;
        }
        multiplySymmetricMatrix(matrixView, searchDirection, matrixProduct);
        const double denominator = computeCompensatedDotProduct(searchDirection, matrixProduct);
        if (!(denominator > 0.0) || !std::isfinite(denominator)) {
            break;
        }
        const double stepLength = residualDotPreconditioned / denominator;
        for (std::size_t index = 0U; index < columnCount; ++index) {
            solutionInOut[index] += stepLength * searchDirection[index];
            residual[index] -= stepLength * matrixProduct[index];
        }
        const double residualNorm = std::sqrt(std::max(0.0, computeCompensatedDotProduct(residual, residual)));
        if (residualNorm <= targetNorm) {
            break;
        }
        applyPreconditioner(residual, preconditioned);
        const double nextDot = computeCompensatedDotProduct(residual, preconditioned);
        const double beta = nextDot / residualDotPreconditioned;
        for (std::size_t index = 0U; index < columnCount; ++index) {
            searchDirection[index] = preconditioned[index] + beta * searchDirection[index];
        }
        residualDotPreconditioned = nextDot;
    }
}

} // namespace

std::expected<void, std::string> solveImplicitBinghamCrustalSpreading(
    const world::voronoiSphere::VoronoiSphereGrid& grid, const CrustalTransportNetwork& network,
    std::span<const double> currentRadiiMeters, std::span<const double> columnSurfaceAreasSquareMeters,
    std::span<const double> inverseSurfaceAreasPerSquareMeter, double substepDurationSeconds,
    std::span<double> plannedEdgeVolumesOut) {
    const std::uint32_t columnCount = grid.totalCellCount;
    const std::size_t edgeCount = network.edges.size();
    if (currentRadiiMeters.size() != columnCount || columnSurfaceAreasSquareMeters.size() != columnCount ||
        inverseSurfaceAreasPerSquareMeter.size() != columnCount || plannedEdgeVolumesOut.size() < edgeCount) {
        return std::unexpected("Implicit crustal spreading received inconsistent buffer dimensions");
    }

    std::vector<double> basalVolumes(edgeCount, 0.0);
    std::vector<double> provisionalRadii(currentRadiiMeters.begin(), currentRadiiMeters.end());
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = network.edges[edgeIndex];
        const double radiusDifference = currentRadiiMeters[edge.firstColumn] - currentRadiiMeters[edge.secondColumn];
        const double basalVolume =
            substepDurationSeconds * computeBasalCrustalEdgeFluxCubicMetersPerSecond(edge, radiusDifference);
        basalVolumes[edgeIndex] = basalVolume;
        provisionalRadii[edge.firstColumn] -= basalVolume * inverseSurfaceAreasPerSquareMeter[edge.firstColumn];
        provisionalRadii[edge.secondColumn] += basalVolume * inverseSurfaceAreasPerSquareMeter[edge.secondColumn];
    }

    world::CompensatedSum weightedRadiusSum{};
    world::CompensatedSum totalAreaSum{};
    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        world::accumulate(weightedRadiusSum, columnSurfaceAreasSquareMeters[column] * provisionalRadii[column]);
        world::accumulate(totalAreaSum, columnSurfaceAreasSquareMeters[column]);
    }
    const double totalArea = world::combined(totalAreaSum);
    const double meanProvisionalRadius = totalArea > 0.0 ? (world::combined(weightedRadiusSum) / totalArea) : 0.0;

    std::vector<double> provisionalOffsets(columnCount, 0.0);
    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        provisionalOffsets[column] = provisionalRadii[column] - meanProvisionalRadius;
    }

    std::vector<std::size_t> rowOffsets(static_cast<std::size_t>(columnCount) + 1U, 0U);
    for (const auto& edge : network.edges) {
        ++rowOffsets[static_cast<std::size_t>(edge.firstColumn) + 1U];
        ++rowOffsets[static_cast<std::size_t>(edge.secondColumn) + 1U];
    }
    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        rowOffsets[static_cast<std::size_t>(column) + 1U] += rowOffsets[column];
    }
    const std::size_t entryCount = rowOffsets.back();
    std::vector<std::uint32_t> neighborCells(entryCount, 0U);
    std::vector<std::uint32_t> neighborEdgeIndices(entryCount, 0U);
    std::vector<std::size_t> writeCursors(rowOffsets.begin(), rowOffsets.end());
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = network.edges[edgeIndex];
        const std::size_t firstSlot = writeCursors[edge.firstColumn]++;
        neighborCells[firstSlot] = edge.secondColumn;
        neighborEdgeIndices[firstSlot] = static_cast<std::uint32_t>(edgeIndex);
        const std::size_t secondSlot = writeCursors[edge.secondColumn]++;
        neighborCells[secondSlot] = edge.firstColumn;
        neighborEdgeIndices[secondSlot] = static_cast<std::uint32_t>(edgeIndex);
    }
    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        const std::size_t begin = rowOffsets[column];
        const std::size_t end = rowOffsets[column + 1U];
        for (std::size_t cursor = begin + 1U; cursor < end; ++cursor) {
            const std::uint32_t keyNeighbor = neighborCells[cursor];
            const std::uint32_t keyEdge = neighborEdgeIndices[cursor];
            std::size_t position = cursor;
            while (position > begin && neighborCells[position - 1U] > keyNeighbor) {
                neighborCells[position] = neighborCells[position - 1U];
                neighborEdgeIndices[position] = neighborEdgeIndices[position - 1U];
                --position;
            }
            neighborCells[position] = keyNeighbor;
            neighborEdgeIndices[position] = keyEdge;
        }
    }

    std::vector<double> edgeConductances(edgeCount, 0.0);
    std::vector<double> edgeYieldHeights(edgeCount, 0.0);
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = network.edges[edgeIndex];
        if (edge.spreadingMobilityCubicMetersPerPascalSecond > 0.0 &&
            edge.surfaceGravityStressFactorPascalsPerMeter > 0.0) {
            edgeConductances[edgeIndex] = substepDurationSeconds * edge.spreadingMobilityCubicMetersPerPascalSecond *
                                          edge.surfaceGravityStressFactorPascalsPerMeter;
            edgeYieldHeights[edgeIndex] = edge.edgeYieldStressPascals / edge.surfaceGravityStressFactorPascalsPerMeter;
        }
    }

    std::vector<double> currentOffsets = provisionalOffsets;
    std::vector<std::int8_t> activeSigns(edgeCount, 0);
    std::vector<std::int8_t> previousActiveSigns(edgeCount, 0);
    std::vector<double> diagonalEntries(columnCount, 0.0);
    std::vector<double> neighborConductances(entryCount, 0.0);
    std::vector<double> rightHandSide(columnCount, 0.0);

    for (std::uint32_t activeIteration = 0U; activeIteration < maximumActiveSetIterations; ++activeIteration) {
        bool anyActive = false;
        for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
            if (!(edgeConductances[edgeIndex] > 0.0)) {
                activeSigns[edgeIndex] = 0;
                continue;
            }
            const auto& edge = network.edges[edgeIndex];
            const double difference = currentOffsets[edge.firstColumn] - currentOffsets[edge.secondColumn];
            if (std::abs(difference) > edgeYieldHeights[edgeIndex]) {
                activeSigns[edgeIndex] = difference >= 0.0 ? 1 : -1;
                anyActive = true;
            } else {
                activeSigns[edgeIndex] = 0;
            }
        }
        if (activeIteration > 0U && activeSigns == previousActiveSigns) {
            break;
        }
        previousActiveSigns = activeSigns;
        if (!anyActive) {
            currentOffsets = provisionalOffsets;
            break;
        }

        for (std::uint32_t column = 0U; column < columnCount; ++column) {
            const std::size_t begin = rowOffsets[column];
            const std::size_t end = rowOffsets[column + 1U];
            world::CompensatedSum conductanceSum{};
            world::CompensatedSum yieldOffsetSum{};
            for (std::size_t slot = begin; slot < end; ++slot) {
                const std::uint32_t edgeIndex = neighborEdgeIndices[slot];
                const std::int8_t sign = activeSigns[edgeIndex];
                if (sign == 0) {
                    neighborConductances[slot] = 0.0;
                    continue;
                }
                const double conductance = edgeConductances[edgeIndex];
                neighborConductances[slot] = conductance;
                world::accumulate(conductanceSum, conductance);
                const auto& edge = network.edges[edgeIndex];
                const double rowSign =
                    (edge.firstColumn == column) ? static_cast<double>(sign) : -static_cast<double>(sign);
                world::accumulate(yieldOffsetSum, rowSign * conductance * edgeYieldHeights[edgeIndex]);
            }
            diagonalEntries[column] = columnSurfaceAreasSquareMeters[column] + world::combined(conductanceSum);
            rightHandSide[column] =
                columnSurfaceAreasSquareMeters[column] * provisionalOffsets[column] + world::combined(yieldOffsetSum);
        }

        const sphericalMultigrid::ScalarMatrixView matrixView{
            .cellCount = columnCount,
            .columnCount = columnCount,
            .radialLayerCount = 1U,
            .hasCentralCore = false,
            .conductanceScale = 1.0,
            .diagonalEntries = diagonalEntries,
            .rowOffsets = rowOffsets,
            .neighborCells = neighborCells,
            .neighborConductances = neighborConductances,
        };
        solveSpdLinearSystem(matrixView, grid.subdivisionLevel, rightHandSide, currentOffsets);
    }

    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        double spreadingVolume = 0.0;
        const std::int8_t sign = activeSigns[edgeIndex];
        if (sign != 0) {
            const auto& edge = network.edges[edgeIndex];
            const double directionSign = static_cast<double>(sign);
            const double excessHeight =
                directionSign * (currentOffsets[edge.firstColumn] - currentOffsets[edge.secondColumn]) -
                edgeYieldHeights[edgeIndex];
            if (excessHeight > 0.0) {
                spreadingVolume = directionSign * edgeConductances[edgeIndex] * excessHeight;
            }
        }
        plannedEdgeVolumesOut[edgeIndex] = basalVolumes[edgeIndex] + spreadingVolume;
    }
    return {};
}

} // namespace derivean::simulation::crustalTectonics
