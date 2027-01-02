#pragma once

#include "planet-run/schema/Snapshot.hpp"
#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/schema/PersistentSurfaceFlowStore.hpp"
#include "surface-flow/schema/SurfaceFlowLedger.hpp"
#include "time/schema/SimulationClock.hpp"

#include <cstdint>
#include <expected>
#include <glm/vec3.hpp>
#include <string>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::surfaceFlowPatch {

enum class PersistentSurfaceFlowSessionSynchronizationResult : std::uint8_t {
    Unchanged = 0U,
    PreservedAcrossDayTime = 1U,
    ResetForGeologicalEpoch = 2U,
};

// Clears all cached world tiles and resets session elapsed time.
void clearPersistentSurfaceFlowStore(PersistentSurfaceFlowStore& store) noexcept;

// Clears the store ONLY when sourceRunIdentity or sourceMatterRevision changes, preserving exact Day-Time
// session continuity across flight, teleports, 2D map views, pause menus, and leaving/re-entering 3D.
bool synchronizePersistentSurfaceFlowStoreSession(PersistentSurfaceFlowStore& store, std::uint64_t sourceRunIdentity,
                                                  std::uint64_t sourceMatterRevision) noexcept;

// Synchronizes store with a committed planet snapshot. Preserves resident SWE waves, tsunami, emergent fissure melt,
// and accreted beds across continuous Day-Time revisions on the same run, resetting only when the run changes or a
// geological epoch jump occurs (Deep-Time step or >= 1 kyr elapsed).
PersistentSurfaceFlowSessionSynchronizationResult synchronizePersistentSurfaceFlowStoreForSnapshot(
    PersistentSurfaceFlowStore& store, const planetRun::Snapshot& planetSnapshot,
    double rebasedAstronomicalClockOffsetSeconds = 0.0);

// Returns true when moving to currentDirectionUnit warrants switching to a different world-space tile.
[[nodiscard]] bool shouldSwitchPersistentSurfaceFlowTile(const PersistentSurfaceFlowStore& store,
                                                         glm::dvec3 currentDirectionUnit, double planetRadiusMeters,
                                                         bool forceCanonicalSelection = false) noexcept;

// Selects the world-anchored tile covering targetDirectionUnit without destroying previously visited tiles.
// Restores exact saved state at deltaTime = 0 and deterministically catches up when session time has advanced.
[[nodiscard]] std::expected<LocalSurfaceFlowPatch*, std::string> selectOrAcquirePersistentSurfaceFlowTile(
    PersistentSurfaceFlowStore& store, const planetRun::Snapshot& planetSnapshot, glm::dvec3 targetDirectionUnit,
    double currentSessionElapsedSeconds, bool forceCanonicalSelection = false, core::WorkQueue* workQueue = nullptr);

// Advances the currently active tile by deltaSeconds and updates store.sessionElapsedSeconds identically.
// Optional astronomicalClockScale accelerates the astronomical tidal/solar forcing clock independently of local
// CFL-bounded hydrodynamic substeps (1.0 preserves exact 1:1 coupling). When synchronizeAstronomicalClock is true,
// tile tidal clocks track startClock continuously across speed switches (including 30x/600x -> 1x) and tile catch-up.
[[nodiscard]] std::expected<simulation::surfaceFlow::SurfaceFlowLedger, std::string>
stepActivePersistentSurfaceFlowTile(PersistentSurfaceFlowStore& store,
                                    const simulation::time::SimulationClock& startClock, double deltaSeconds,
                                    core::WorkQueue* workQueue = nullptr, double astronomicalClockScale = 1.0,
                                    bool synchronizeAstronomicalClock = false);

// Returns a pointer to the currently active tile, or nullptr if none is active.
[[nodiscard]] LocalSurfaceFlowPatch* activePersistentSurfaceFlowTile(PersistentSurfaceFlowStore& store) noexcept;
[[nodiscard]] const LocalSurfaceFlowPatch* activePersistentSurfaceFlowTile(
    const PersistentSurfaceFlowStore& store) noexcept;

} // namespace derivean::engine::surfaceFlowPatch
