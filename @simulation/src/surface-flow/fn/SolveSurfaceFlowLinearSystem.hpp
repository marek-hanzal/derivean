#pragma once

#include "surface-flow/schema/SurfaceFlowGraph.hpp"
#include "surface-flow/schema/SurfaceFlowWorkspace.hpp"

#include <cstdint>
#include <expected>
#include <span>
#include <stop_token>
#include <string>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::surfaceFlow {

// Deterministic Jacobi-preconditioned Conjugate Gradient solver (Hestenes & Stiefel 1952) for the
// strictly diagonally dominant SPD Casulli (1990) free-surface elevation increment system:
//   (diagonalEntries[i] * x[i]) - sum_{e=(i,j)} edgeWeights[e] * x[j] = rightHandSide[i].
// Uses fixed-size chunk reductions so execution with nullptr, 1 thread, or N WorkQueue threads
// yields 100% bit-for-bit identical IEEE-754 results.
[[nodiscard]] std::expected<std::uint32_t, std::string> solveSurfaceFlowLinearSystem(
    const SurfaceFlowGraph& graph, std::span<const double> diagonalEntriesSquareMeters,
    std::span<const double> edgeMatrixWeightsSquareMeters, std::span<const double> rightHandSideCubicMeters,
    double relativeTolerance, std::uint32_t maximumIterations, SurfaceFlowWorkspace& workspace,
    std::stop_token cancellation = {}, core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::surfaceFlow
