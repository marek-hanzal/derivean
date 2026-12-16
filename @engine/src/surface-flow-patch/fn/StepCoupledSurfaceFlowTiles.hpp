#pragma once

#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/schema/PersistentSurfaceFlowStore.hpp"
#include "surface-flow/schema/SurfaceFlowLedger.hpp"
#include "time/schema/SimulationClock.hpp"

#include <expected>
#include <span>
#include <string>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::surfaceFlowPatch {

// Collects activePatch plus any synchronized active cardinal same-face neighbors currently in store.tiles,
// sorted deterministically by WorldSurfaceFlowTileKey.
[[nodiscard]] std::vector<LocalSurfaceFlowPatch*> collectSynchronizedCoupledTileGroup(
    PersistentSurfaceFlowStore& store, LocalSurfaceFlowPatch& activePatch);

// Advances a sorted group of two or more synchronized non-overlapping canonical tiles strictly independently
// under identical canonical world-space Flather open-boundary conditions (guaranteeing 0.000000 m camera-path
// invariance across neighbor visits, focus changes, evictions, and cube-face crossings), recording exact
// per-tile cumulative ledgers, spatially aggregated group totals, and physical cross-seam discharge diagnostics.
[[nodiscard]] std::expected<simulation::surfaceFlow::SurfaceFlowLedger, std::string> stepCoupledSurfaceFlowTiles(
    PersistentSurfaceFlowStore& store, std::span<LocalSurfaceFlowPatch* const> coupledTiles,
    const simulation::time::SimulationClock& startClock, double deltaSeconds, core::WorkQueue* workQueue = nullptr);

} // namespace derivean::engine::surfaceFlowPatch
