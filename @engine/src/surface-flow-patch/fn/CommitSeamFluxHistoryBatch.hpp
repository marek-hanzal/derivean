#pragma once

#include "surface-flow-patch/schema/ArenaStagedSeamFluxBatch.hpp"
#include "surface-flow-patch/schema/CoupledSurfaceFlowDomainLayout.hpp"
#include "surface-flow-patch/schema/PersistentSurfaceFlowStore.hpp"
#include "surface-flow-patch/schema/SurfaceFlowSeamFluxRecord.hpp"
#include "surface-flow-patch/schema/WorldSurfaceFlowSeamKey.hpp"
#include "surface-flow-patch/service/SurfaceFlowSeamFluxHistory.hpp"

#include <expected>
#include <map>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {

using StagedSeamFluxHistoryBatch = std::map<WorldSurfaceFlowSeamKey, SurfaceFlowSeamFluxHistoryChannel>;

// Acquires (or copy-on-write forks from store) a staged seam-flux history channel with store session identity.
[[nodiscard]] SurfaceFlowSeamFluxHistoryChannel& acquireStagedSeamFluxHistory(
    const PersistentSurfaceFlowStore& store, StagedSeamFluxHistoryBatch& stagedHistories,
    const WorldSurfaceFlowSeamKey& seamKey);

// Stages and validates all coupled domain seam-binding records across substeps into stagedHistories without mutating
// store.
[[nodiscard]] std::expected<void, std::string> stageCoupledSeamFluxRecords(
    const PersistentSurfaceFlowStore& store, const CoupledSurfaceFlowDomainLayout& layout,
    std::span<const std::vector<SurfaceFlowSeamFluxRecord>> substepSeamRecords,
    StagedSeamFluxHistoryBatch& stagedHistories);

// Stages and validates all outgoing deferred outer-seam flux records into stagedHistories without mutating store.
[[nodiscard]] std::expected<void, std::string> stageDeferredOuterSeamFluxRecords(
    const PersistentSurfaceFlowStore& store,
    std::span<const std::pair<WorldSurfaceFlowSeamKey, SurfaceFlowSeamFluxRecord>> pendingRecords,
    StagedSeamFluxHistoryBatch& stagedHistories);

// Copies final coupled seam edge discharges from store.coupledStateBuffer into store.
void commitCoupledSeamEdgeDischarges(PersistentSurfaceFlowStore& store, const CoupledSurfaceFlowDomainLayout& layout);

// Atomically moves validated staged COW seam-flux histories into store.seamFluxHistories.
void commitStagedSeamFluxHistoryBatch(PersistentSurfaceFlowStore& store, StagedSeamFluxHistoryBatch& stagedHistories);

// Commits deferred outer-seam obligation metadata (keys, first mandatory substeps, pending receiver masks) into store.
void commitDeferredOuterSeamObligations(
    PersistentSurfaceFlowStore& store,
    std::span<const std::pair<WorldSurfaceFlowSeamKey, SurfaceFlowSeamFluxRecord>> pendingRecords,
    bool inspectHotAndArchivedTileSubsteps = true);

// Zero-allocation H06 pre-commit validation of arena-staged coupled and deferred outer seam flux batches without
// mutating store or copy-on-write cloning active tail pages.
[[nodiscard]] std::expected<void, std::string> validateArenaStagedSeamFluxBatches(
    const PersistentSurfaceFlowStore& store, const ArenaStagedSeamFluxBatch& coupledSeamBatch,
    const ArenaStagedSeamFluxBatch& deferredOuterSeamBatch);

// Appends previously validated arena-staged coupled and deferred outer seam flux entries directly into
// store.seamFluxHistories.
void commitArenaStagedSeamFluxBatches(PersistentSurfaceFlowStore& store,
                                      const ArenaStagedSeamFluxBatch& coupledSeamBatch,
                                      const ArenaStagedSeamFluxBatch& deferredOuterSeamBatch);

// Commits deferred outer-seam obligation metadata from an arena-staged batch into store.
void commitDeferredOuterSeamObligationsFromBatch(PersistentSurfaceFlowStore& store,
                                                 const ArenaStagedSeamFluxBatch& deferredOuterSeamBatch,
                                                 bool inspectHotAndArchivedTileSubsteps = true);

} // namespace derivean::engine::surfaceFlowPatch
