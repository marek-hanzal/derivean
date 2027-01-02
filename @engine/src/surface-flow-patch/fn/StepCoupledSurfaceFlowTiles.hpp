#pragma once

#include "frame-arena/fn/ArenaScratchContainers.hpp"
#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/schema/PersistentSurfaceFlowStore.hpp"
#include "surface-flow/schema/SurfaceFlowLedger.hpp"
#include "time/schema/SimulationClock.hpp"

#include <expected>
#include <span>
#include <stop_token>
#include <string>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::surfaceFlowPatch {

// Collects ALL synchronized active tiles belonging to activePatch's canonical world-fixed coupled domain
// currently present in store.tiles, sorted deterministically by WorldSurfaceFlowTileKey.
// Zero-allocation variant populating a caller-owned arena vector with the synchronized active tiles in activePatch's
// canonical coupled domain (plus any expanded wavefront tiles).
void collectSynchronizedCoupledTileGroupInArena(PersistentSurfaceFlowStore& store, LocalSurfaceFlowPatch& activePatch,
                                                frameArena::ArenaVector<LocalSurfaceFlowPatch*>& groupOut,
                                                core::WorkQueue* workQueue = nullptr);

[[nodiscard]] std::vector<LocalSurfaceFlowPatch*> collectSynchronizedCoupledTileGroup(
    PersistentSurfaceFlowStore& store, LocalSurfaceFlowPatch& activePatch, core::WorkQueue* workQueue = nullptr);

// Advances a sorted group of synchronized non-overlapping canonical tiles jointly inside one conservative
// finite-volume SurfaceFlowGraph (including rotated cross-cube-face seams), evaluating every shared seam
// exactly once with opposite-sign +-Q volume, mass, momentum, bulk enthalpy, and radiative skin enthalpy
// fluxes, accounting exact per-tile cumulative ledgers, and recording bounded per-tick seam flux histories.
[[nodiscard]] std::expected<simulation::surfaceFlow::SurfaceFlowLedger, std::string> stepCoupledSurfaceFlowTiles(
    PersistentSurfaceFlowStore& store, std::span<LocalSurfaceFlowPatch* const> coupledTiles,
    const simulation::time::SimulationClock& startClock, double deltaSeconds, core::WorkQueue* workQueue = nullptr,
    bool externalInputsAlreadyChecked = false, std::stop_token cancellation = {}, double astronomicalClockScale = 1.0);

} // namespace derivean::engine::surfaceFlowPatch
