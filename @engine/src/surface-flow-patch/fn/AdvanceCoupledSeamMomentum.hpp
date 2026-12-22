#pragma once

#include "surface-flow-patch/fn/AdvanceSurfaceFlowMomentumOperators.hpp"
#include "surface-flow-patch/schema/CoupledSurfaceFlowDomainLayout.hpp"
#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"
#include "surface-flow/schema/SurfaceFlowGraph.hpp"
#include "surface-flow/schema/SurfaceFlowState.hpp"

#include <cstddef>
#include <span>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {

// Builds per-tile four-border coupled seam and tangential halo discharge views from readDischarges.
[[nodiscard]] std::vector<TileFourBorderDischarges> buildTileBorderDischargeViews(
    const CoupledSurfaceFlowDomainLayout& layout, std::size_t tileCount, std::span<const double> readDischarges);

// Advances staggered discharges across every coupled inter-tile seam edge for either the Coriolis or advection phase.
void advanceSeamEdgeMomentum(std::span<LocalSurfaceFlowPatch* const> coupledTiles,
                             const CoupledSurfaceFlowDomainLayout& layout,
                             const simulation::surfaceFlow::SurfaceFlowGraph& coupledGraph,
                             const simulation::surfaceFlow::SurfaceFlowState& coupledState,
                             std::span<const double> readDischarges, std::span<double> writeDischarges,
                             bool applyCoriolis, double spinAngularVelocity, double substepSeconds,
                             bool runCoriolisPhase) noexcept;

} // namespace derivean::engine::surfaceFlowPatch
