#pragma once

#include "surface-flow-patch/fn/AdvanceCoupledDomainThermalSkin.hpp"
#include "surface-flow-patch/schema/ArenaStagedSeamFluxBatch.hpp"
#include "surface-flow-patch/schema/StripThermalLedgerAccumulators.hpp"

#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::engine::surfaceFlowPatch {

// Pre-reserves worst-case entry and payload capacity on seamFluxBatchOut before entering inner scratch checkpoints
// so caller-owned arena storage can never reallocate above a nested checkpoint on the same scratch arena.
void reserveSeamFluxBatchForCoupledLayout(const CoupledSurfaceFlowDomainLayout& layout,
                                          ArenaStagedSeamFluxBatch* seamFluxBatchOut);

// Extracts exact per-seam flux entries into an arena-staged batch and opposite-sign per-tile seam boundary volumes and
// maximum discharges without heap allocations.
void collectCoupledDomainSeamFluxRecords(
    const CoupledSurfaceFlowDomainLayout& layout, const simulation::surfaceFlow::SurfaceFlowGraph& coupledGraph,
    const simulation::surfaceFlow::SurfaceFlowState& coupledState, const PreStepThermalSkinSnapshot& preStepSnapshot,
    const simulation::surfaceFlow::SurfaceFlowWorkspace& workspace, std::size_t tileCount,
    std::uint64_t canonicalSubstepIndex, bool useCoupledRadiativeSkin, std::span<double> tileSeamBoundaryVolumesOut,
    std::span<double> tileSeamMaximumDischargesOut, ArenaStagedSeamFluxBatch* seamFluxBatchOut);

// Deterministically reduces strip-ordered thermal and volume accumulators into per-tile SurfaceFlowLedgers.
void reduceCoupledDomainTileLedgers(
    std::span<LocalSurfaceFlowPatch* const> coupledTiles, const CoupledSurfaceFlowDomainLayout& layout,
    const simulation::surfaceFlow::SurfaceFlowState& coupledState, std::span<const TileVolumeTotals> initialTileTotals,
    std::span<const double> tileDeferredBoundaryVolumesCubicMeters,
    std::span<const double> tileSeamBoundaryVolumesCubicMeters, std::span<const double> tileSeamMaximumDischarges,
    std::span<const StripThermalLedgerAccumulators> stripAccumulators, std::size_t stripsPerTile,
    std::uint32_t linearSolverIterations, std::span<simulation::surfaceFlow::SurfaceFlowLedger> tileLedgersOut);

} // namespace derivean::engine::surfaceFlowPatch
