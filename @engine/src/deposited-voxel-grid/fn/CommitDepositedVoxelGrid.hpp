#pragma once

#include "ballistic-voxels/schema/ActiveBallisticVoxel.hpp"
#include "deposited-voxel-grid/schema/DepositedVoxelChartPatch.hpp"
#include "deposited-voxel-grid/schema/DepositedVoxelCommitResult.hpp"
#include "history/schema/CausalEventBatch.hpp"
#include "history/schema/HistoryEventRecord.hpp"

#include <cstdint>
#include <expected>
#include <string>

namespace derivean::simulation::history {
class CausalHistoryLedger;
} // namespace derivean::simulation::history

namespace derivean::engine::depositedVoxelGrid {

// Commits a landed voxel column into patches, emitting a sub-second-accurate SurfaceTile causal event entry into
// eventBatchOut (when provided) and propagating mandatory patch-channel append failures cleanly.
[[nodiscard]] std::expected<DepositedVoxelCommitResult, std::string>
commitLandedVoxelIntoDepositedPatchChannelWithBatch(
    DepositedVoxelPatchHistoryChannel& patches, const ballisticVoxels::ActiveBallisticVoxel& voxel,
    double planetRadiusMeters, simulation::history::CausalEventBatch* eventBatchOut, std::uint64_t runIdentifier = 0U,
    simulation::history::HistoryDomainKind domainKind = simulation::history::HistoryDomainKind::SurfaceBolides,
    simulation::history::HistoryEventKind eventKind = simulation::history::HistoryEventKind::EjectaDeposition,
    std::uint32_t sequenceIndex = 0U);

void commitLandedVoxelIntoDepositedPatchChannel(
    DepositedVoxelPatchHistoryChannel& patches, const ballisticVoxels::ActiveBallisticVoxel& voxel,
    double planetRadiusMeters, simulation::history::CausalHistoryLedger* historyLedger = nullptr,
    std::uint64_t runIdentifier = 0U,
    simulation::history::HistoryDomainKind domainKind = simulation::history::HistoryDomainKind::SurfaceBolides,
    simulation::history::HistoryEventKind eventKind = simulation::history::HistoryEventKind::EjectaDeposition);

} // namespace derivean::engine::depositedVoxelGrid
