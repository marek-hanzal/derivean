#pragma once

#include "surface-flow/schema/SurfaceFlowGraph.hpp"
#include "surface-flow/schema/SurfaceFlowState.hpp"
#include "surface-flow/schema/SurfaceFlowWorkspace.hpp"

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::surfaceFlow::detail {

// Net-volume Flux-Corrected Transport positivity limiter: keeps implicit M-matrix transport untouched whenever
// nextVolume >= 0 and scales donor outflows strictly so mobileDepthMeters >= 0 unconditionally. Absorbs sub-4-ULP
// drainage cancellation residuals on zero-inflow drained donors conservatively onto the dominant outgoing edge flux
// so pairwise sum(delta V) == 0 holds identically. Fuses nextMobileVolumes and chunk boundary-flux totals into Pass 0,
// returning true when no limiting or edge adjustment was required so callers skip the post-limiter volume pass.
[[nodiscard]] bool applySurfaceFlowPositivityLimiter(const SurfaceFlowGraph& graph, const SurfaceFlowState& state,
                                                     SurfaceFlowWorkspace& workspace, core::WorkQueue* workQueue);

} // namespace derivean::simulation::surfaceFlow::detail
