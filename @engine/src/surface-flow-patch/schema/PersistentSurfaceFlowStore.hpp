#pragma once

#include "history/schema/HistoryConsumerCursor.hpp"
#include "live-surface-time/schema/ExactLiveSurfaceTimestamp.hpp"
#include "sample-time/schema/SampleTime.hpp"
#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"
#include "surface-flow-patch/schema/ArchivedSurfaceFlowTileState.hpp"
#include "surface-flow-patch/schema/CoupledSurfaceFlowDomainLayout.hpp"
#include "surface-flow-patch/schema/PersistentSurfaceFlowTileEntry.hpp"
#include "surface-flow-patch/schema/PreStepThermalSkinSnapshot.hpp"
#include "surface-flow-patch/schema/QuiescentAmbientOceanReference.hpp"
#include "surface-flow-patch/schema/WorldSurfaceFlowSeamKey.hpp"
#include "surface-flow-patch/schema/WorldSurfaceFlowTileKey.hpp"
#include "surface-flow-patch/service/SurfaceFlowSeamFluxHistory.hpp"
#include "surface-flow/schema/SurfaceFlowGraph.hpp"
#include "surface-flow/schema/SurfaceFlowState.hpp"
#include "surface-flow/schema/SurfaceFlowWorkspace.hpp"

#include <cstddef>
#include <cstdint>
#include <map>
#include <memory>
#include <optional>
#include <set>
#include <utility>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {

// Camera-independent persistent store of non-overlapping world-anchored local surface-flow tiles
// partitioned into canonical world-fixed coupled domains for one committed (sourceRunIdentity,
// sourceMatterRevision) snapshot session. Hot runtime solver tiles are bounded by maximumCachedActiveTiles,
// cold archive memory is bounded by maximumArchivedTiles, and inter-tile seam discharges and flux histories
// are preserved losslessly across evictions and binary disk serialization.
struct PersistentSurfaceFlowStore {
    std::uint64_t sourceRunIdentity = 0U;
    std::uint64_t sourceMatterRevision = 0U;
    bool hasEpochClock = false;
    liveSurfaceTime::ExactLiveSurfaceTimestamp lastEpochTimestamp{};
    simulation::time::TimeMode lastEpochTimeMode = simulation::time::TimeMode::DeepTime;
    double sessionElapsedSeconds = 0.0;
    std::uint64_t completedCanonicalSubsteps = 0U;
    double maximumCatchUpSeconds = defaultLocalFlowMaximumCatchUpSeconds;
    std::size_t maximumCachedActiveTiles = defaultLocalFlowMaximumCachedActiveTiles;
    std::size_t maximumCachedInactiveTiles = defaultLocalFlowMaximumCachedInactiveTiles;
    std::size_t maximumArchivedTiles = defaultLocalFlowMaximumArchivedTiles;
    bool enableAstronomicalForcing = true;
    bool initializeWithAmbientOceanWaves = true;
    std::uint64_t nextAccessSequence = 0U;
    std::uint64_t nextPatchRevision = 0U;
    std::uint64_t evictedActiveTileCount = 0U;
    std::uint64_t evictedArchivedTileCount = 0U;
    std::optional<WorldSurfaceFlowTileKey> activeTileKey{};
    QuiescentAmbientOceanReference lastAmbientOceanReference{};
    std::shared_ptr<const simulation::surfaceFlow::SurfaceFlowGraph> sharedGraph{};
    simulation::surfaceFlow::SurfaceFlowWorkspace sharedWorkspace{};
    simulation::surfaceFlow::SurfaceFlowState sharedRollbackState{};
    CoupledSurfaceFlowDomainLayout cachedCoupledDomainLayout{};
    simulation::surfaceFlow::SurfaceFlowGraph cachedCoupledDomainGraph{};
    simulation::surfaceFlow::SurfaceFlowState coupledStateBuffer{};
    simulation::surfaceFlow::SurfaceFlowState coupledRollbackStateBuffer{};
    std::vector<double> coupledSkinTemperaturesBuffer{};
    std::vector<float> coupledBreakingFoamBuffer{};
    std::vector<float> coupledBreakingFoamScratchBuffer{};
    std::vector<double> coupledMomentumScratchDischarges{};
    PreStepThermalSkinSnapshot coupledThermalSkinSnapshot{};
    bool coupledStateBufferResident = false;
    std::vector<const LocalSurfaceFlowPatch*> residentCoupledTilePointers{};
    std::vector<std::uint64_t> residentCoupledTileDigests{};
    std::vector<std::uint64_t> residentCoupledTileSubsteps{};
    std::vector<double> residentCoupledTileElapsedSeconds{};
    std::map<WorldSurfaceFlowTileKey, PersistentSurfaceFlowTileEntry> tiles{};
    std::map<WorldSurfaceFlowTileKey, ArchivedSurfaceFlowTileState> archivedTiles{};
    std::map<WorldSurfaceFlowSeamKey, std::vector<double>> seamEdgeDischargesSquareMetersPerSecond{};
    std::map<WorldSurfaceFlowSeamKey, SurfaceFlowSeamFluxHistoryChannel> seamFluxHistories{};
    // Read-only consumer lookup cursors (never mutate physical flux application state).
    std::map<std::pair<WorldSurfaceFlowTileKey, WorldSurfaceFlowSeamKey>, simulation::history::HistoryConsumerCursor>
        seamConsumerCursors{};
    // Authoritative last physically applied canonical substep per (run, revision, receiverTile, seam).
    std::map<SurfaceFlowSeamApplicationKey, std::uint64_t> seamLastPhysicallyAppliedSubsteps{};
    std::set<WorldSurfaceFlowSeamKey> deferredOuterSeamKeys{};
    std::map<WorldSurfaceFlowSeamKey, std::uint64_t> seamFirstMandatorySubsteps{};
    std::map<WorldSurfaceFlowSeamKey, std::uint8_t> seamPendingReceiverMasks{};
    std::map<WorldSurfaceFlowTileKey, std::uint64_t> tileLastKnownCompletedSubsteps{};
};

} // namespace derivean::engine::surfaceFlowPatch
