#pragma once

#include <cstddef>
#include <cstdint>
#include <expected>
#include <span>
#include <stop_token>
#include <string>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::surfaceFlow {

// Solves stiff symmetric positive definite M-matrix surface-flow systems via Notay (2010)
// double-pairwise strong-edge algebraic aggregation multigrid preconditioned conjugate gradient.
// Deterministic across all worker counts (1T == NT bit-identical).
[[nodiscard]] std::expected<std::uint32_t, std::string> solveStiffSurfaceFlowWithAlgebraicMultigrid(
    std::span<const double> diagonalEntriesSquareMeters, std::span<const std::size_t> compressedRowOffsets,
    std::span<const std::uint32_t> compressedNeighborCells, std::span<const double> compressedNeighborWeights,
    std::span<const double> rightHandSideCubicMeters, double relativeTolerance, std::uint32_t maximumIterations,
    std::span<double> deltaDepthOutMeters, std::stop_token cancellation, core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::surfaceFlow
