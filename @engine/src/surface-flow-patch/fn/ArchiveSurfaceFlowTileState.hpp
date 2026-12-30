#pragma once

#include "planet-run/schema/Snapshot.hpp"
#include "surface-flow-patch/schema/ArchivedSurfaceFlowDomainBundle.hpp"
#include "surface-flow-patch/schema/ArchivedSurfaceFlowTileState.hpp"
#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/schema/PersistentSurfaceFlowStore.hpp"
#include "surface-flow-patch/schema/PreparedSurfaceFlowDomain.hpp"
#include "surface-flow-patch/schema/WorldSurfaceFlowTileKey.hpp"
#include "time/schema/SimulationClock.hpp"

#include <cstddef>
#include <cstdint>
#include <expected>
#include <span>
#include <stop_token>
#include <string>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::surfaceExplorer {
struct UnifiedAuthoritativeElevationSampler;
} // namespace derivean::engine::surfaceExplorer

namespace derivean::engine::surfaceFlowPatch {

// Packs all evolved authoritative fluid, crust, thermal, discharge, clock, and ledger fields of an active
// world surface-flow tile into a compact cold archive before evicting the tile from the hot solver cache.
[[nodiscard]] ArchivedSurfaceFlowTileState archiveLocalSurfaceFlowPatch(
    const LocalSurfaceFlowPatch& patch, std::uint64_t lastAccessSequence = 0U,
    const PersistentSurfaceFlowStore* store = nullptr);

// Reconstructs a hot LocalSurfaceFlowPatch from planetSnapshot and overlays the archived dynamic physical
// state bit-for-bit without losing any substeps, fluxes, temperatures, or ledger history.
[[nodiscard]] bool restoreArchivedSurfaceFlowTile(
    LocalSurfaceFlowPatch& patch, const ArchivedSurfaceFlowTileState& archivedState,
    const planetRun::Snapshot& planetSnapshot, core::WorkQueue* workQueue = nullptr, bool populateBaseOverlay = true,
    const surfaceExplorer::UnifiedAuthoritativeElevationSampler* sharedElevationSampler = nullptr,
    std::stop_token cancellation = {});

// Acquires tileKey in store.tiles, restoring from store.archivedTiles if archived or initializing fresh at baseClock.
[[nodiscard]] std::expected<LocalSurfaceFlowPatch*, std::string> acquireOrRestoreSurfaceFlowTileEntry(
    PersistentSurfaceFlowStore& store, const planetRun::Snapshot& planetSnapshot,
    const WorldSurfaceFlowTileKey& tileKey, const simulation::time::SimulationClock& baseClock,
    double planetRadiusMeters, core::WorkQueue* workQueue, bool& newlyInsertedInOut, bool populateBaseOverlay = true,
    const surfaceExplorer::UnifiedAuthoritativeElevationSampler* sharedElevationSampler = nullptr,
    std::stop_token cancellation = {});

// Acquires or restores all tiles in domainKeys into store.tiles using one shared authoritative elevation sampler
// (initializing missing tiles in parallel on workQueue when available while inserting in deterministic key order).
[[nodiscard]] std::expected<std::vector<LocalSurfaceFlowPatch*>, std::string> acquireOrRestoreSurfaceFlowDomainEntries(
    PersistentSurfaceFlowStore& store, const planetRun::Snapshot& planetSnapshot,
    std::span<const WorldSurfaceFlowTileKey> domainKeys, const WorldSurfaceFlowTileKey& primaryTileKey,
    const simulation::time::SimulationClock& baseClock, double planetRadiusMeters, core::WorkQueue* workQueue,
    bool& newlyInsertedInOut, std::stop_token cancellation = {});

// Atomically validates and archives a prepared domain's active tiles, seam discharges, and histories into store.
[[nodiscard]] std::expected<ArchivedSurfaceFlowDomainBundle, std::string> archivePreparedSurfaceFlowDomainIntoStore(
    PersistentSurfaceFlowStore& store, const PreparedSurfaceFlowDomain& preparedDomain);

// Copies any currently archived or hot evolved tiles, seam discharges, and seam flux histories belonging to
// targetKey's canonical coupled domain into an isolated bundle for private background catch-up.
[[nodiscard]] ArchivedSurfaceFlowDomainBundle extractArchivedSurfaceFlowDomainBundle(
    const PersistentSurfaceFlowStore& store, const WorldSurfaceFlowTileKey& targetKey, double planetRadiusMeters);

// Bounds the hot runtime cache to limit entries for targetActiveState using domain-atomic eviction (so no
// canonical coupled domain is ever half-evicted) while enforcing store.maximumArchivedTiles on cold storage.
void evictAndArchiveOldestTilesAboveLimit(PersistentSurfaceFlowStore& store, bool targetActiveState, std::size_t limit,
                                          const WorldSurfaceFlowTileKey& protectedKey, double planetRadiusMeters = 0.0);

} // namespace derivean::engine::surfaceFlowPatch
