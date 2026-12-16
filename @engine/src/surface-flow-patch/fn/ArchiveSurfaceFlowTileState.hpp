#pragma once

#include "planet-run/schema/Snapshot.hpp"
#include "surface-flow-patch/schema/ArchivedSurfaceFlowTileState.hpp"
#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/schema/PersistentSurfaceFlowStore.hpp"
#include "surface-flow-patch/schema/WorldSurfaceFlowTileKey.hpp"

#include <cstddef>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::surfaceFlowPatch {

// Packs all evolved authoritative fluid, crust, thermal, discharge, clock, and ledger fields of an active
// world surface-flow tile into a compact cold archive before evicting the tile from the hot solver cache.
[[nodiscard]] ArchivedSurfaceFlowTileState archiveLocalSurfaceFlowPatch(const LocalSurfaceFlowPatch& patch);

// Reconstructs a hot LocalSurfaceFlowPatch from planetSnapshot and overlays the archived dynamic physical
// state bit-for-bit without losing any substeps, fluxes, temperatures, or ledger history.
[[nodiscard]] bool restoreArchivedSurfaceFlowTile(LocalSurfaceFlowPatch& patch,
                                                  const ArchivedSurfaceFlowTileState& archivedState,
                                                  const planetRun::Snapshot& planetSnapshot,
                                                  core::WorkQueue* workQueue = nullptr);

// Bounds the hot runtime cache to limit entries for targetActiveState while archiving every evicted active
// tile losslessly into store.archivedTiles so zero physical history is ever discarded.
void evictAndArchiveOldestTilesAboveLimit(PersistentSurfaceFlowStore& store, bool targetActiveState, std::size_t limit,
                                          const WorldSurfaceFlowTileKey& protectedKey);

} // namespace derivean::engine::surfaceFlowPatch
