#pragma once

#include "surface-flow-patch/fn/AdvanceCoupledDomainThermalSkin.hpp"
#include "surface-flow-patch/schema/StripThermalLedgerAccumulators.hpp"

#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {

// Extracts exact per-seam flux records and opposite-sign per-tile seam boundary volumes and maximum discharges.
void collectCoupledDomainSeamFluxRecords(
    const CoupledSurfaceFlowDomainLayout& layout, const simulation::surfaceFlow::SurfaceFlowGraph& coupledGraph,
    const simulation::surfaceFlow::SurfaceFlowState& coupledState, const PreStepThermalSkinSnapshot& preStepSnapshot,
    const simulation::surfaceFlow::SurfaceFlowWorkspace& workspace, std::size_t tileCount,
    std::uint64_t canonicalSubstepIndex, bool useCoupledRadiativeSkin, std::vector<double>& tileSeamBoundaryVolumesOut,
    std::vector<double>& tileSeamMaximumDischargesOut, std::vector<SurfaceFlowSeamFluxRecord>* seamRecordsOut);

// Deterministically reduces strip-ordered thermal and volume accumulators into per-tile SurfaceFlowLedgers.
void reduceCoupledDomainTileLedgers(
    std::span<LocalSurfaceFlowPatch* const> coupledTiles, const CoupledSurfaceFlowDomainLayout& layout,
    const simulation::surfaceFlow::SurfaceFlowState& coupledState, std::span<const TileVolumeTotals> initialTileTotals,
    std::span<const double> tileDeferredBoundaryVolumesCubicMeters,
    std::span<const double> tileSeamBoundaryVolumesCubicMeters, std::span<const double> tileSeamMaximumDischarges,
    std::span<const StripThermalLedgerAccumulators> stripAccumulators, std::size_t stripsPerTile,
    std::uint32_t linearSolverIterations, std::vector<simulation::surfaceFlow::SurfaceFlowLedger>& tileLedgersOut);

} // namespace derivean::engine::surfaceFlowPatch
