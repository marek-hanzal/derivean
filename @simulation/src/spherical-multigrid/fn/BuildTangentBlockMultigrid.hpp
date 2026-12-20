#pragma once

#include "spherical-multigrid/schema/TangentBlockMultigridOperator.hpp"

#include <cstdint>
#include <expected>
#include <span>
#include <string>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::sphericalMultigrid {

// Builds a strictly symmetric SPD 2x2-block Galerkin coarse hierarchy A_c = P^T A_f P over @world's Voronoi levels
// using exact geodesic SO(2) tangent parallel-transport prolongation matrices. Callers must keep a built hierarchy
// intact (never partially overwrite finest blocks against stale diagonal inverses or coarse levels) or rebuild it.
[[nodiscard]] std::expected<TangentBlockMultigridHierarchy, std::string> buildTangentBlockMultigridHierarchy(
    const TangentBlockMatrixView& finestMatrix, std::uint32_t finestSubdivisionLevel,
    std::uint32_t coarseCycleCount = 2U, core::WorkQueue* workQueue = nullptr);

// Zero-allocation in-place rebuild of a strictly symmetric SPD 2x2-block Galerkin hierarchy reusing cached coarse CSR
// topologies and direct fine-entry -> coarse-entry slot maps across Picard iterations.
[[nodiscard]] std::expected<void, std::string> rebuildTangentBlockMultigridHierarchy(
    const TangentBlockMatrixView& finestMatrix, std::uint32_t finestSubdivisionLevel, std::uint32_t coarseCycleCount,
    float smootherDampingFactor, TangentBlockMultigridHierarchy& hierarchyInOut,
    TangentBlockMultigridBuildScratch& buildScratchInOut, core::WorkQueue* workQueue = nullptr);

// Applies one strictly symmetric SPD 2x2-block multigrid cycle approximating A^{-1} * rightHandSide -> solutionOut.
// Vectors use interleaved layout [east_0, north_0, east_1, north_1, ...]. When precomputedMaximumAbsoluteRightHandSide
// is positive, skips the redundant parallel max-abs scan used for power-of-two float32 scaling. When
// residualForInnerProduct and chunkInnerProductSumsOut are supplied, fuses deterministic chunked <r, z_MG> accumulation
// into the finest post-smooth unscale pass with zero extra WorkQueue barrier.
void applyTangentBlockMultigridPreconditioner(
    const TangentBlockMatrixView& finestMatrix, const TangentBlockMultigridHierarchy& hierarchy,
    std::span<const double> rightHandSide, std::span<double> solutionOut, TangentBlockMultigridWorkspace& workspace,
    core::WorkQueue* workQueue = nullptr, double precomputedMaximumAbsoluteRightHandSide = -1.0,
    std::span<const double> residualForInnerProduct = {}, std::vector<double>* chunkInnerProductSumsOut = nullptr);

} // namespace derivean::simulation::sphericalMultigrid
