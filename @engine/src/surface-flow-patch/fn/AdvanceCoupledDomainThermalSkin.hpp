#pragma once

#include "surface-flow-patch/schema/CoupledSurfaceFlowDomainLayout.hpp"
#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/schema/PreStepThermalSkinSnapshot.hpp"
#include "surface-flow-patch/schema/SurfaceFlowSeamFluxRecord.hpp"
#include "surface-flow/schema/SurfaceFlowConfiguration.hpp"
#include "surface-flow/schema/SurfaceFlowGraph.hpp"
#include "surface-flow/schema/SurfaceFlowLedger.hpp"
#include "surface-flow/schema/SurfaceFlowState.hpp"
#include "surface-flow/schema/SurfaceFlowWorkspace.hpp"

#include <cstdint>
#include <span>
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
};

// Captures pre-substep elevations, volumes, densities, skin anomalies, and per-tile initial volume totals
// across the coupled domain before hydrodynamics runs.
void captureCoupledDomainThermalSkinSnapshot(const simulation::surfaceFlow::SurfaceFlowGraph& coupledGraph,
                                             const simulation::surfaceFlow::SurfaceFlowState& coupledState,
                                             std::span<const double> coupledSkinTemperaturesKelvin,
                                             std::span<const double> coupledCrustThicknessesMeters,
                                             const CoupledSurfaceFlowDomainLayout& layout,
                                             const simulation::surfaceFlow::SurfaceFlowConfiguration& configuration,
                                             PreStepThermalSkinSnapshot& snapshotOut,
                                             std::vector<TileVolumeTotals>& initialTileTotalsOut,
                                             core::WorkQueue* workQueue = nullptr);

// Conservatively advects radiative skin anomalies across all coupled internal and seam edges, advances the
// coupled two-layer thermal/phase balance per cell, partitions exact per-tile SurfaceFlowLedgers (with exact
// +-Q seam volume cancellation), and optionally extracts exact per-seam SurfaceFlowSeamFluxRecords.
void advanceCoupledDomainRadiativeSkinAndLedgers(
    std::span<LocalSurfaceFlowPatch* const> coupledTiles, const CoupledSurfaceFlowDomainLayout& layout,
    const simulation::surfaceFlow::SurfaceFlowGraph& coupledGraph,
    simulation::surfaceFlow::SurfaceFlowState& coupledState, std::span<double> coupledSkinTemperaturesKelvin,
    std::span<double> coupledCrustThicknessesMeters, PreStepThermalSkinSnapshot& preStepSnapshot,
    std::span<const TileVolumeTotals> initialTileTotals, std::span<const double> tileDeferredBoundaryVolumesCubicMeters,
    const simulation::surfaceFlow::SurfaceFlowWorkspace& workspace, double substepSeconds, double runningElapsedSeconds,
    std::uint64_t canonicalSubstepIndex, bool useCoupledRadiativeSkin, std::uint32_t linearSolverIterations,
    core::WorkQueue* workQueue, std::vector<simulation::surfaceFlow::SurfaceFlowLedger>& tileLedgersOut,
    std::vector<SurfaceFlowSeamFluxRecord>* seamRecordsOut);

// Replays a recorded per-tick seam flux history with exact opposite sign (+Q for secondTile, -Q for firstTile)
// onto a deferred neighbor tile, conserving volume, mass, bulk enthalpy, and radiative skin enthalpy.
[[nodiscard]] DeferredSeamReplayTotals applyOppositeSignSeamFluxHistoryToDeferredTile(
    LocalSurfaceFlowPatch& deferredTile, const WorldSurfaceFlowSeamDescriptor& descriptor,
    bool deferredTileIsSecondSide, std::span<const SurfaceFlowSeamFluxRecord> fluxRecords) noexcept;

// Aggregates spatially partitioned per-tile ledgers from one coupled substep into a single domain ledger.
[[nodiscard]] simulation::surfaceFlow::SurfaceFlowLedger aggregateSpatialTileLedgers(
    std::span<const simulation::surfaceFlow::SurfaceFlowLedger> tileLedgers,
    std::uint32_t linearSolverIterations) noexcept;

// Persists final coupled seam discharges and bounded per-tick seam flux histories into the persistent store.
void recordCoupledSeamFluxHistory(PersistentSurfaceFlowStore& store, const CoupledSurfaceFlowDomainLayout& layout,
                                  std::span<const std::vector<SurfaceFlowSeamFluxRecord>> substepSeamRecords);

} // namespace derivean::engine::surfaceFlowPatch
