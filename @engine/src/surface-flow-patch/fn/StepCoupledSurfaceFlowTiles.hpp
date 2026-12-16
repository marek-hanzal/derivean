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
// sorted deterministically by WorldSurfaceFlowTileKey so coupled evolution is independent of active focus.
[[nodiscard]] std::vector<LocalSurfaceFlowPatch*> collectSynchronizedCoupledTileGroup(
    PersistentSurfaceFlowStore& store, LocalSurfaceFlowPatch& activePatch);

// Advances a sorted group of two or more synchronized non-overlapping canonical tiles jointly across their
// shared seams with conservative finite-volume edge fluxes, persisting updated seam discharges and committing
// atomically only when every substep and full-interval conservation check passes.
[[nodiscard]] std::expected<simulation::surfaceFlow::SurfaceFlowLedger, std::string> stepCoupledSurfaceFlowTiles(
    PersistentSurfaceFlowStore& store, std::span<LocalSurfaceFlowPatch* const> coupledTiles,
    const simulation::time::SimulationClock& startClock, double deltaSeconds, core::WorkQueue* workQueue = nullptr);

} // namespace derivean::engine::surfaceFlowPatch
