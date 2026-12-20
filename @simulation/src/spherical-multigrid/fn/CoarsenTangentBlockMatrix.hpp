#pragma once

#include "spherical-multigrid/fn/BuildTangentBlockMultigrid.hpp"

#include <expected>
#include <string>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::sphericalMultigrid {

[[nodiscard]] bool invertSymmetricPositiveDefinite2x2(const Block2x2& block, Block2x2& inverseOut) noexcept;

// Computes Galerkin-coarsened 2x2 tangent-block operator P^T A P in double precision over one 4-ary transfer level.
[[nodiscard]] std::expected<TangentBlockMultigridLevel, std::string> coarsenTangentBlockLevel(
    const TangentBlockMatrixView& fineMatrix, const SphericalHierarchyTransfer& transfer,
    core::WorkQueue* workQueue = nullptr);

// Zero-allocation in-place Galerkin coarsening reusing cached static coarse CSR topology and direct fine-entry ->
// coarse-entry slot map across Picard rebuilds (bit-for-bit identical to cold coarsenTangentBlockLevel).
[[nodiscard]] std::expected<void, std::string> coarsenTangentBlockLevelInPlace(
    const TangentBlockMatrixView& fineMatrix, const SphericalHierarchyTransfer& transfer,
    TangentBlockMultigridLevel& coarseLevelInOut, std::vector<std::uint32_t>& fineSlotToCoarseEntryInOut,
    core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::sphericalMultigrid
