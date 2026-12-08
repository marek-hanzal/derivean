#pragma once

#include "gpu/type/CompactPlanetCellSnapshot.hpp"
#include "planet/type/PlanetState.hpp"
#include "surface/cache/type/CachedSurfaceRegion.hpp"
#include "replay/type/CommittedSimulationEventLedger.hpp"
#include "surface/modification/type/PersistentModifiedSurfaceSite.hpp"
#include "replay/type/VisitedSurfaceRegionHistory.hpp"
#include "time/type/SimulationClock.hpp"

#include <cstdint>
#include <unordered_map>
#include <vector>

namespace derivean::render::simulation {

// O(1) move-captured backup of SurfaceRegionPersistenceState containers and optional pre-reset
// host PlanetState saved when a GPU planet reset is recorded onto an open command buffer so a
// cancelled or failed GPU submission restores pre-reset state without copying full-region caches (#134).
struct PlanetResetPersistenceBackup {
    bool isValid = false;
    bool hasSavedCurrentPlanetState = false;
    derivean::simulation::planet::PlanetState savedCurrentPlanetState{};
    CommittedSimulationEventLedger committedSimulationEvents{};
    std::uint64_t cachedOrbitalMacroEpoch = 0ULL;
    std::uint64_t activeSurfaceBufferMacroEpoch = 0ULL;
    std::uint64_t activePlanetSnapshotEpoch = 0ULL;
    std::uint64_t lastCapturedPlanetCompletedStepCount = 0ULL;
    bool hasCapturedPlanetSynchronizedClock = false;
    derivean::simulation::time::SimulationClock lastCapturedPlanetSynchronizedClock{};
    double lastCapturedPlanetSynchronizedTimeSeconds = -1.0;
    std::unordered_map<std::uint64_t, engine::gpu::CompactPlanetCellSnapshot> recordedPlanetCellSnapshots;
    std::vector<CachedSurfaceRegion> surfaceRegionCache;
    std::vector<VisitedSurfaceRegionHistory> visitedRegionHistories;
    std::vector<PersistentModifiedSurfaceSite> persistentModifiedSites;
    std::uint64_t nextLocalModificationIdentifier = 0ULL;
    VisitedSurfaceRegionHistory activeRegionHistory{};
};

} // namespace derivean::render::simulation
