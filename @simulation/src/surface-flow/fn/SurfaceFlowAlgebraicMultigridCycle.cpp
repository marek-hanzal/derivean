#include "surface-flow/fn/SurfaceFlowAlgebraicMultigridInternal.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::surfaceFlow::detail {
namespace {

void sweepGaussSeidel(const AlgebraicMultigridLevel& level, std::span<const double> rightHandSide,
                      std::span<double> solution, bool reverseOrder) noexcept {
    const std::size_t nodeCount = level.nodeCount;
    const auto* rowOffsets = level.rowOffsets.data();
    const auto* neighbors = level.neighborNodes.data();
    const auto* weights = level.neighborWeights.data();
    const auto* inverseDiagonals = level.inverseDiagonalEntries.data();
    if (!reverseOrder) {
        for (std::size_t node = 0U; node < nodeCount; ++node) {
            double sum = rightHandSide[node];
            for (std::size_t slot = rowOffsets[node]; slot < rowOffsets[node + 1U]; ++slot) {
                sum += weights[slot] * solution[neighbors[slot]];
            }
            solution[node] = inverseDiagonals[node] * sum;
        }
    } else {
        for (std::size_t node = nodeCount; node-- > 0U;) {
            double sum = rightHandSide[node];
            for (std::size_t slot = rowOffsets[node]; slot < rowOffsets[node + 1U]; ++slot) {
                sum += weights[slot] * solution[neighbors[slot]];
            }
            solution[node] = inverseDiagonals[node] * sum;
        }
    }
}

} // namespace

void applyAlgebraicMultigridCycle(std::vector<AlgebraicMultigridLevel>& levels, std::size_t levelIndex,
                                  std::span<const double> rightHandSide, std::span<double> solution) {
    auto& level = levels[levelIndex];
    if (levelIndex + 1U == levels.size()) {
        if (level.hasCoarsestCholesky) {
            sphericalMultigrid::solveDenseCholesky(level.coarsestCholesky, rightHandSide, solution);
            return;
        }
        std::ranges::fill(solution, 0.0);
        for (int sweep = 0; sweep < 10; ++sweep) {
            sweepGaussSeidel(level, rightHandSide, solution, false);
        }
        for (int sweep = 0; sweep < 10; ++sweep) {
            sweepGaussSeidel(level, rightHandSide, solution, true);
        }
        return;
    }

    sweepGaussSeidel(level, rightHandSide, solution, false);
    auto& nextLevel = levels[levelIndex + 1U];
    std::ranges::fill(nextLevel.rightHandSide, 0.0);
    const std::size_t nodeCount = level.nodeCount;
    for (std::size_t node = 0U; node < nodeCount; ++node) {
        double product = level.diagonalEntries[node] * solution[node];
        for (std::size_t slot = level.rowOffsets[node]; slot < level.rowOffsets[node + 1U]; ++slot) {
            product -= level.neighborWeights[slot] * solution[level.neighborNodes[slot]];
        }
        nextLevel.rightHandSide[level.aggregateByFineNode[node]] += (rightHandSide[node] - product);
    }
    std::ranges::fill(nextLevel.solution, 0.0);
    const std::uint32_t repetitions =
        (levelIndex + 2U == levels.size() && nextLevel.hasCoarsestCholesky) ? 1U : coarseCycleRepetitions;
    for (std::uint32_t cycle = 0U; cycle < repetitions; ++cycle) {
        applyAlgebraicMultigridCycle(levels, levelIndex + 1U, nextLevel.rightHandSide, nextLevel.solution);
    }
    for (std::size_t node = 0U; node < nodeCount; ++node) {
        solution[node] += nextLevel.solution[level.aggregateByFineNode[node]];
    }
    sweepGaussSeidel(level, rightHandSide, solution, true);
}

} // namespace derivean::simulation::surfaceFlow::detail
