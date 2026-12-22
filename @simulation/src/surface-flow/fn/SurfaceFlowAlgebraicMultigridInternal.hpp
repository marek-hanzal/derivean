#pragma once

#include "spherical-multigrid/fn/DenseCholeskySolver.hpp"

#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <vector>

namespace derivean::simulation::surfaceFlow::detail {

inline constexpr std::uint32_t unassignedAggregateIndex = std::numeric_limits<std::uint32_t>::max();
inline constexpr double strongCouplingThreshold = 0.25;
inline constexpr double diagonalDominanceSingletonRatio = 1.0e4;
inline constexpr std::size_t coarsestTargetNodeCount = 128U;
inline constexpr std::size_t maximumDenseCholeskyDimension = 512U;
inline constexpr std::size_t maximumHierarchyLevels = 10U;
inline constexpr std::uint32_t coarseCycleRepetitions = 2U;

struct AlgebraicMultigridLevel {
    std::size_t nodeCount = 0U;
    std::vector<double> diagonalEntries;
    std::vector<double> inverseDiagonalEntries;
    std::vector<double> excessDiagonalEntries;
    std::vector<std::size_t> rowOffsets;
    std::vector<std::uint32_t> neighborNodes;
    std::vector<double> neighborWeights;
    std::vector<std::uint32_t> aggregateByFineNode;
    std::vector<double> rightHandSide;
    std::vector<double> solution;
    sphericalMultigrid::DenseCholeskyFactor coarsestCholesky{};
    bool hasCoarsestCholesky = false;
};

void buildCoarseAlgebraicMultigridLevels(std::vector<AlgebraicMultigridLevel>& levels);

void applyAlgebraicMultigridCycle(std::vector<AlgebraicMultigridLevel>& levels, std::size_t levelIndex,
                                  std::span<const double> rightHandSide, std::span<double> solution);

} // namespace derivean::simulation::surfaceFlow::detail
