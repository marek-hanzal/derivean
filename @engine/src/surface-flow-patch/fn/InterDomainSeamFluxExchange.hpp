#pragma once

#include "history/schema/HistoryConsumerCursor.hpp"
#include "surface-flow-patch/schema/ArenaStagedSeamFluxBatch.hpp"
#include "surface-flow-patch/schema/CoupledSurfaceFlowDomainLayout.hpp"
#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/schema/PersistentSurfaceFlowStore.hpp"
#include "surface-flow-patch/schema/PreStepThermalSkinSnapshot.hpp"
#include "surface-flow-patch/schema/SurfaceFlowSeamObligationState.hpp"
#include "surface-flow-patch/schema/WorldSurfaceFlowSeamKey.hpp"
#include "surface-flow-patch/service/SurfaceFlowSeamFluxHistory.hpp"
#include "surface-flow/schema/SurfaceFlowGraph.hpp"
#include "surface-flow/schema/SurfaceFlowState.hpp"
#include "surface-flow/schema/SurfaceFlowWorkspace.hpp"

#include <cstdint>
#include <expected>
#include <map>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::surfaceFlowPatch {

// Computes a deterministic 64-bit hydrodynamic state digest to detect external physical inputs
// (such as wave pulses, dike placement, or excavation) without altering autonomous camera-invariant flow.
[[nodiscard]] std::uint64_t computeTileHydrodynamicStateDigest(const LocalSurfaceFlowPatch& patch) noexcept;

// Updates patch.lastCommittedStateDigest after initialization, stepping, or restoration.
void markCommittedTileStateDigest(LocalSurfaceFlowPatch& patch) noexcept;

// Scans hot store tiles for any external physical state input since the last committed tick.
void detectExternalPhysicalInputsInStore(PersistentSurfaceFlowStore& store, core::WorkQueue* workQueue = nullptr);

// When any tile in groupInOut (or a directly adjacent synchronized permeable neighbor) carries an external
// physical input, expands groupInOut deterministically across permeable wet seams up to the hot tile budget.
void expandCoupledWavefrontGroup(PersistentSurfaceFlowStore& store, std::vector<LocalSurfaceFlowPatch*>& groupInOut,
                                 core::WorkQueue* workQueue = nullptr);

void expandCoupledWavefrontGroupInArena(PersistentSurfaceFlowStore& store,
                                        frameArena::ArenaVector<LocalSurfaceFlowPatch*>& groupInOut,
                                        core::WorkQueue* workQueue = nullptr);

// Appends a canonical substep seam flux record into a PagedHistoryChannel in O(1) on contiguous tail or O(log pages)
// on duplicate verification: accepts identical duplicates idempotently and rejects conflicting amounts or
// non-monotonic out-of-order substeps.
[[nodiscard]] std::expected<void, std::string> appendSeamFluxRecordChecked(SurfaceFlowSeamFluxHistoryChannel& channel,
                                                                           const SurfaceFlowSeamFluxRecord& record);

// Merges all records from source into destination via appendSeamFluxRecordChecked so no historical records are lost.
[[nodiscard]] std::expected<void, std::string> mergeSeamFluxHistoryChannel(
    SurfaceFlowSeamFluxHistoryChannel& destination, const SurfaceFlowSeamFluxHistoryChannel& source);

// Looks up a canonical substep record on seamKey using O(1) sequential cursor check with O(log pages) lowerBoundByKey
// fallback, explicitly distinguishing no-expected-flux, explicit-zero, available, pending, and coverage errors.
[[nodiscard]] SeamFluxLookupResult lookupSeamFluxRecordWithCursor(const PersistentSurfaceFlowStore& store,
                                                                  const WorldSurfaceFlowSeamKey& seamKey,
                                                                  std::uint64_t canonicalSubstepIndex,
                                                                  simulation::history::HistoryConsumerCursor& cursor,
                                                                  std::uint64_t expectedProducerCompletedSubsteps = 0U,
                                                                  std::uint64_t minimumRequiredSubstep = 0U);

// Applies one signed volume, mass, bulk-enthalpy, and skin-enthalpy seam flux increment conservatively to a cell.
void applyConservativeSeamFluxDeltaToCell(simulation::surfaceFlow::SurfaceFlowCellState& cell,
                                          double cellAreaSquareMeters, double* skinTemperatureKelvinInOut,
                                          double deltaVolumeCubicMeters, double deltaMassKilograms,
                                          double deltaBulkEnthalpyJoules, double deltaSkinEnthalpyJoules) noexcept;

// Consumes any committed deferred outer-seam flux records matching runningCanonicalSubstep with exact opposite
// sign (+Q for secondTile, -Q for firstTile), masking out consumed border sides from Flather open boundaries.
// Strictly separates read cursors from physical application watermarks so repeating the same substep is idempotent
// with zero delta. When stagedPhysicalApplySubsteps is provided, physical watermarks are staged into it instead of
// mutating store directly so coupled steps commit atomically.
[[nodiscard]] std::expected<void, std::string> applyCommittedDeferredOuterSeamFluxesForSubstep(
    PersistentSurfaceFlowStore& store, std::span<LocalSurfaceFlowPatch* const> coupledTiles,
    const CoupledSurfaceFlowDomainLayout& layout, const simulation::surfaceFlow::SurfaceFlowGraph& coupledGraph,
    simulation::surfaceFlow::SurfaceFlowState& coupledState, std::span<double> coupledSkinTemperaturesKelvin,
    std::uint64_t runningCanonicalSubstep, std::span<std::uint8_t> tileConsumedBorderMasksOut,
    std::span<double> tileDeferredBoundaryVolumesOut,
    std::map<SurfaceFlowSeamApplicationKey, std::uint64_t>* stagedPhysicalApplySubsteps = nullptr,
    std::span<std::uint8_t> tileReceivedExternalInputOut = {});

// Extracts exact outgoing outer-seam flux entries on uncoupled permeable borders of tiles with active physical
// inputs directly into an arena-staged batch with zero heap allocations.
void collectOutgoingDeferredOuterSeamFluxesForSubstep(
    const PersistentSurfaceFlowStore& store, std::span<LocalSurfaceFlowPatch* const> coupledTiles,
    const CoupledSurfaceFlowDomainLayout& layout, const PreStepThermalSkinSnapshot& preStepSnapshot,
    const simulation::surfaceFlow::SurfaceFlowWorkspace& workspace,
    std::span<const std::uint8_t> tileConsumedBorderMasks, std::uint64_t runningCanonicalSubstep,
    bool useCoupledRadiativeSkin, ArenaStagedSeamFluxBatch& pendingBatchOut);

// Atomically validates and stages seam-history merges for a map of incoming seam histories against store without
// mutating store on error.
[[nodiscard]] std::expected<std::map<WorldSurfaceFlowSeamKey, SurfaceFlowSeamFluxHistoryChannel>, std::string>
stageValidatedSeamFluxHistoryMerges(
    const PersistentSurfaceFlowStore& store,
    const std::map<WorldSurfaceFlowSeamKey, SurfaceFlowSeamFluxHistoryChannel>& incomingHistories);

// Atomically validates and commits collected outgoing deferred outer-seam flux records into store.
[[nodiscard]] std::expected<void, std::string> commitOutgoingDeferredOuterSeamFluxRecords(
    PersistentSurfaceFlowStore& store,
    std::span<const std::pair<WorldSurfaceFlowSeamKey, SurfaceFlowSeamFluxRecord>> pendingRecords);

// Resolves the highest known completed canonical substep for tileKey across hot tiles, cold archives, and metadata.
[[nodiscard]] std::uint64_t resolveKnownCompletedSubstepsForTile(const PersistentSurfaceFlowStore& store,
                                                                 const WorldSurfaceFlowTileKey& tileKey) noexcept;

// Returns true while seamKey carries unconsumed deferred outer-seam physical flux obligations for any receiver tile.
[[nodiscard]] bool seamHasUnconsumedPhysicalObligation(const PersistentSurfaceFlowStore& store,
                                                       const WorldSurfaceFlowSeamKey& seamKey) noexcept;

// Merges deferred outer-seam obligation metadata and physical application watermarks into store after validation.
void mergeDeferredSeamMetadataIntoStore(PersistentSurfaceFlowStore& store,
                                        const SurfaceFlowSeamObligationState& obligations);

} // namespace derivean::engine::surfaceFlowPatch
