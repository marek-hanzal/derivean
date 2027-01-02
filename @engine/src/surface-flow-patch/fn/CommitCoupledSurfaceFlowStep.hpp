#pragma once

#include "surface-flow-patch/fn/CommitSeamFluxHistoryBatch.hpp"
#include "surface-flow-patch/schema/ArenaStagedSeamFluxBatch.hpp"
#include "surface-flow-patch/schema/CoupledSurfaceFlowDomainLayout.hpp"
#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/schema/PersistentSurfaceFlowStore.hpp"
#include "surface-flow-patch/schema/SurfaceFlowSeamFluxRecord.hpp"
#include "surface-flow-patch/schema/SurfaceFlowSeamObligationState.hpp"
#include "surface-flow-patch/schema/WorldSurfaceFlowSeamKey.hpp"
#include "surface-flow/schema/SurfaceFlowLedger.hpp"
#include "time/schema/SimulationClock.hpp"

#include <cstdint>
#include <map>
#include <span>
#include <utility>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::surfaceFlowPatch {

// Packs per-tile dynamic cell, internal discharge, thermal skin, and breaking-foam state into the store's coupled
// domain working buffers in parallel.
void packCoupledSurfaceFlowStateFromTiles(PersistentSurfaceFlowStore& store,
                                          std::span<LocalSurfaceFlowPatch* const> coupledTiles,
                                          const CoupledSurfaceFlowDomainLayout& layout, core::WorkQueue* workQueue);

// Atomically commits validated coupled-domain tile states, cumulative ledgers, physical seam application watermarks,
// seam discharges, validated arena-staged seam-flux histories, deferred outer-seam obligations, and resident tracking.
void commitCoupledSurfaceFlowStepToStore(
    PersistentSurfaceFlowStore& store, std::span<LocalSurfaceFlowPatch* const> coupledTiles,
    const CoupledSurfaceFlowDomainLayout& layout, std::uint64_t runningCanonicalSubstep, double runningElapsedSeconds,
    const simulation::time::SimulationClock& stepClock, std::span<const std::uint8_t> tileReceivedExternalInput,
    std::span<const simulation::surfaceFlow::SurfaceFlowLedger> perTileSubstepLedgersFlat, std::size_t substepCount,
    const std::map<SurfaceFlowSeamApplicationKey, std::uint64_t>& stagedPhysicalApplySubsteps,
    const ArenaStagedSeamFluxBatch& coupledSeamBatch, const ArenaStagedSeamFluxBatch& deferredOuterSeamBatch,
    core::WorkQueue* workQueue);

} // namespace derivean::engine::surfaceFlowPatch
