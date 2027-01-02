#pragma once

#include "history/schema/HistoryConsumerCursor.hpp"
#include "surface-flow-patch/schema/ArenaStagedSeamFluxBatch.hpp"
#include "surface-flow-patch/schema/CoupledSurfaceFlowDomainLayout.hpp"
#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/schema/PreStepThermalSkinSnapshot.hpp"
#include "surface-flow-patch/service/SurfaceFlowSeamFluxHistory.hpp"
#include "surface-flow/schema/SurfaceFlowConfiguration.hpp"
#include "surface-flow/schema/SurfaceFlowGraph.hpp"
#include "surface-flow/schema/SurfaceFlowLedger.hpp"
#include "surface-flow/schema/SurfaceFlowState.hpp"
#include "surface-flow/schema/SurfaceFlowWorkspace.hpp"

#include <cstdint>
#include <expected>
#include <span>
#include <string>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::surfaceFlowPatch {

struct PersistentSurfaceFlowStore;

struct TileVolumeTotals {
    double mobileVolumeCubicMeters = 0.0;
    double totalVolumeCubicMeters = 0.0;
};

struct DeferredSeamReplayTotals {
    double appliedVolumeCubicMeters = 0.0;
    double appliedMassKilograms = 0.0;
    double appliedBulkEnthalpyJoules = 0.0;
    double appliedSkinEnthalpyJoules = 0.0;
    bool valid = true;
    std::uint64_t invalidCanonicalSubstepIndex = 0U;
};

// Captures pre-substep elevations, volumes, densities, skin anomalies, and per-tile initial volume totals
// across the coupled domain before hydrodynamics runs.
void captureCoupledDomainThermalSkinSnapshot(const simulation::surfaceFlow::SurfaceFlowGraph& coupledGraph,
                                             const simulation::surfaceFlow::SurfaceFlowState& coupledState,
                                             std::span<const double> coupledSkinTemperaturesKelvin,
                                             const CoupledSurfaceFlowDomainLayout& layout,
                                             const simulation::surfaceFlow::SurfaceFlowConfiguration& configuration,
                                             PreStepThermalSkinSnapshot& snapshotOut,
                                             std::span<TileVolumeTotals> initialTileTotalsOut,
                                             core::WorkQueue* workQueue = nullptr);

// Conservatively advects radiative skin anomalies across all coupled internal and seam edges, advances the
// coupled two-layer thermal/phase balance per cell, partitions exact per-tile SurfaceFlowLedgers (with exact
// +-Q seam volume cancellation), and optionally appends exact per-seam flux entries into an arena-staged batch.
void advanceCoupledDomainRadiativeSkinAndLedgers(
    std::span<LocalSurfaceFlowPatch* const> coupledTiles, const CoupledSurfaceFlowDomainLayout& layout,
    const simulation::surfaceFlow::SurfaceFlowGraph& coupledGraph,
    simulation::surfaceFlow::SurfaceFlowState& coupledState, std::span<double> coupledSkinTemperaturesKelvin,
    PreStepThermalSkinSnapshot& preStepSnapshot, std::span<const TileVolumeTotals> initialTileTotals,
    std::span<const double> tileDeferredBoundaryVolumesCubicMeters,
    const simulation::surfaceFlow::SurfaceFlowWorkspace& workspace, double substepSeconds, double runningElapsedSeconds,
    std::uint64_t canonicalSubstepIndex, bool useCoupledRadiativeSkin, std::uint32_t linearSolverIterations,
    core::WorkQueue* workQueue, std::span<simulation::surfaceFlow::SurfaceFlowLedger> tileLedgersOut,
    ArenaStagedSeamFluxBatch* seamFluxBatchOut);

// Replays a recorded per-tick seam flux history with exact opposite sign (+Q for secondTile, -Q for firstTile)
// onto a deferred neighbor tile, conserving volume, mass, bulk enthalpy, and radiative skin enthalpy.
// When consumerCursor is supplied, consumes strictly unpublished-to-cursor records sequentially in O(1) per record
// up to maximumCanonicalSubstep (0 = replay all remaining records).
[[nodiscard]] DeferredSeamReplayTotals applyOppositeSignSeamFluxHistoryToDeferredTile(
    LocalSurfaceFlowPatch& deferredTile, const WorldSurfaceFlowSeamDescriptor& descriptor,
    bool deferredTileIsSecondSide, const SurfaceFlowSeamFluxHistoryChannel& fluxHistory,
    simulation::history::HistoryConsumerCursor* consumerCursor = nullptr,
    std::uint64_t maximumCanonicalSubstep = 0U) noexcept;

// Aggregates spatially partitioned per-tile ledgers from one coupled substep into a single domain ledger.
[[nodiscard]] simulation::surfaceFlow::SurfaceFlowLedger aggregateSpatialTileLedgers(
    std::span<const simulation::surfaceFlow::SurfaceFlowLedger> tileLedgers,
    std::uint32_t linearSolverIterations) noexcept;

// Persists final coupled seam discharges and unbounded paged per-tick seam flux histories into the persistent store.
[[nodiscard]] std::expected<void, std::string> recordCoupledSeamFluxHistory(
    PersistentSurfaceFlowStore& store, const CoupledSurfaceFlowDomainLayout& layout,
    std::span<const std::vector<SurfaceFlowSeamFluxRecord>> substepSeamRecords);

} // namespace derivean::engine::surfaceFlowPatch
