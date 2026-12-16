#pragma once

#include "surface-flow-patch/schema/CoupledSurfaceFlowDomainLayout.hpp"
#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/schema/PersistentSurfaceFlowStore.hpp"
#include "surface-flow-patch/schema/PreStepThermalSkinSnapshot.hpp"
#include "surface-flow-patch/schema/SurfaceFlowSeamFluxRecord.hpp"
#include "surface-flow-patch/schema/WorldSurfaceFlowSeamKey.hpp"
#include "surface-flow/schema/SurfaceFlowGraph.hpp"
#include "surface-flow/schema/SurfaceFlowState.hpp"
#include "surface-flow/schema/SurfaceFlowWorkspace.hpp"

#include <cstdint>
#include <span>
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
void detectExternalPhysicalInputsInStore(PersistentSurfaceFlowStore& store,
                                         core::WorkQueue* workQueue = nullptr) noexcept;

// When any tile in groupInOut (or a directly adjacent synchronized permeable neighbor) carries an external
// physical input, expands groupInOut deterministically across permeable wet seams up to the hot tile budget.
void expandCoupledWavefrontGroup(PersistentSurfaceFlowStore& store, std::vector<LocalSurfaceFlowPatch*>& groupInOut,
                                 core::WorkQueue* workQueue = nullptr);

// Consumes any committed deferred outer-seam flux records matching runningCanonicalSubstep with exact opposite
// sign (+Q for secondTile, -Q for firstTile), masking out consumed border sides from Flather open boundaries.
void applyCommittedDeferredOuterSeamFluxesForSubstep(
    const PersistentSurfaceFlowStore& store, std::span<LocalSurfaceFlowPatch* const> coupledTiles,
    const CoupledSurfaceFlowDomainLayout& layout, const simulation::surfaceFlow::SurfaceFlowGraph& coupledGraph,
    simulation::surfaceFlow::SurfaceFlowState& coupledState, std::span<double> coupledSkinTemperaturesKelvin,
    std::uint64_t runningCanonicalSubstep, std::vector<std::uint8_t>& tileConsumedBorderMasksOut,
    std::vector<double>& tileDeferredBoundaryVolumesOut);

// Extracts exact outgoing outer-seam flux records on uncoupled permeable borders of tiles with active physical
// inputs so deferred neighbors later catch up with exact +-Q volume, mass, bulk enthalpy, and skin enthalpy.
void collectOutgoingDeferredOuterSeamFluxesForSubstep(
    const PersistentSurfaceFlowStore& store, std::span<LocalSurfaceFlowPatch* const> coupledTiles,
    const CoupledSurfaceFlowDomainLayout& layout, const PreStepThermalSkinSnapshot& preStepSnapshot,
    const simulation::surfaceFlow::SurfaceFlowWorkspace& workspace,
    std::span<const std::uint8_t> tileConsumedBorderMasks, std::uint64_t runningCanonicalSubstep,
    bool useCoupledRadiativeSkin,
    std::vector<std::pair<WorldSurfaceFlowSeamKey, SurfaceFlowSeamFluxRecord>>& pendingRecordsOut);

// Commits collected outgoing deferred outer-seam flux records into store after a validated coupled step.
void commitOutgoingDeferredOuterSeamFluxRecords(
    PersistentSurfaceFlowStore& store,
    std::span<const std::pair<WorldSurfaceFlowSeamKey, SurfaceFlowSeamFluxRecord>> pendingRecords);

} // namespace derivean::engine::surfaceFlowPatch
