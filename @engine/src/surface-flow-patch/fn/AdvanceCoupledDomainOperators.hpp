#pragma once

#include "surface-flow-patch/schema/CoupledSurfaceFlowDomainLayout.hpp"
#include "surface-flow-patch/schema/LocalAstronomicalTidalForcing.hpp"
#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"
#include "surface-flow/schema/SurfaceFlowGraph.hpp"
#include "surface-flow/schema/SurfaceFlowState.hpp"
#include "time/schema/SimulationClock.hpp"

#include <span>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::surfaceFlowPatch {

// Advances staggered discharges across every tile internal edge AND every coupled inter-tile seam edge
// (including rotated cross-cube-face seams) via exact Arakawa C-grid Coriolis rotation and Courant-bounded
// upwind momentum advection. Strictly zero on quiescent zero-discharge states.
void advanceCoupledDomainMomentumPreStep(std::span<LocalSurfaceFlowPatch* const> coupledTiles,
                                         const CoupledSurfaceFlowDomainLayout& layout,
                                         const simulation::surfaceFlow::SurfaceFlowGraph& coupledGraph,
                                         simulation::surfaceFlow::SurfaceFlowState& coupledState,
                                         const LocalAstronomicalTidalForcing& forcing, double substepSeconds,
                                         std::vector<double>& scratchDischarges, core::WorkQueue* workQueue = nullptr);

// Applies domain-consistent astronomical tidal/solar potential, domain-wide Boussinesq baroclinic buoyancy
// (zero step discontinuity across internal seams), and outer-rim Flather open-boundary characteristics strictly
// on uncoupled permeable faces.
void applyCoupledDomainAstronomicalForcing(std::span<LocalSurfaceFlowPatch* const> coupledTiles,
                                           const CoupledSurfaceFlowDomainLayout& layout,
                                           const simulation::surfaceFlow::SurfaceFlowGraph& coupledGraph,
                                           simulation::surfaceFlow::SurfaceFlowState& coupledState,
                                           const LocalAstronomicalTidalForcing& forcing,
                                           std::span<const std::uint8_t> tileConsumedDeferredBorderMasks = {},
                                           core::WorkQueue* workQueue = nullptr, double elapsedSeconds = 0.0);

} // namespace derivean::engine::surfaceFlowPatch
