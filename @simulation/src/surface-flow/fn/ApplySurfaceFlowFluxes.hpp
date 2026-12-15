#pragma once

#include "surface-flow/schema/SurfaceFlowConfiguration.hpp"
#include "surface-flow/schema/SurfaceFlowGraph.hpp"
#include "surface-flow/schema/SurfaceFlowState.hpp"
#include "surface-flow/schema/SurfaceFlowWorkspace.hpp"

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::surfaceFlow {

struct SurfaceFlowFluxSummary {
    double boundaryVolumeFluxCubicMeters = 0.0;
    double viscousDissipationEnergyJoules = 0.0;
    double maximumUnitDischargeSquareMetersPerSecond = 0.0;
};

// Recovers paired edge discharges from deltaDepthMeters, applies strict per-cell positivity
// outflow limiting so mobileDepthMeters >= 0 unconditionally while preserving bit-identical paired
// volume transfers, evaluates viscous + turbulent shear dissipation (S11), and computes next mobile volumes.
[[nodiscard]] SurfaceFlowFluxSummary applyLimitedSurfaceFlowFluxes(const SurfaceFlowGraph& graph,
                                                                   SurfaceFlowState& state, double stepDurationSeconds,
                                                                   const SurfaceFlowConfiguration& configuration,
                                                                   SurfaceFlowWorkspace& workspace,
                                                                   core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::surfaceFlow
