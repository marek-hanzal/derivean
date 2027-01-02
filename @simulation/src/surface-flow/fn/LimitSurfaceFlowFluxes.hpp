#pragma once

#include "surface-flow/schema/SurfaceFlowGraph.hpp"
#include "surface-flow/schema/SurfaceFlowState.hpp"
#include "surface-flow/schema/SurfaceFlowWorkspace.hpp"

#include <limits>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::surfaceFlow::detail {

// Snaps sub-4-ULP IEEE-754 subtraction cancellation dust (currentVolume - scale * outflow == +1 ULP) on fully drained
// cells cleanly to 0.0 so a zero-mass cell never runs radiative cooling on attometer-scale roundoff.
[[nodiscard]] inline double snapDrainedVolumeRoundoffDust(double rawNextVolume, double currentVolume,
                                                          double outflowMagnitude) noexcept {
    if (!(rawNextVolume > 0.0)) {
        return 0.0;
    }
    if (outflowMagnitude > 0.0 &&
        rawNextVolume <= 4.0 * std::numeric_limits<double>::epsilon() * (currentVolume + outflowMagnitude)) {
        return 0.0;
    }
    return rawNextVolume;
}

// Net-volume Flux-Corrected Transport positivity limiter: keeps implicit M-matrix transport untouched whenever
// nextVolume >= 0 and scales donor outflows strictly so mobileDepthMeters >= 0 unconditionally. Fuses nextMobileVolumes
// and chunk boundary-flux totals into Pass 0, returning true when no limiting was required so callers skip Pass 3.
[[nodiscard]] bool applySurfaceFlowPositivityLimiter(const SurfaceFlowGraph& graph, const SurfaceFlowState& state,
                                                     SurfaceFlowWorkspace& workspace, core::WorkQueue* workQueue);

} // namespace derivean::simulation::surfaceFlow::detail
