#pragma once

#include "surface-flow/schema/SurfaceFlowConfiguration.hpp"
#include "surface-flow/schema/SurfaceFlowGraph.hpp"
#include "surface-flow/schema/SurfaceFlowState.hpp"
#include "surface-flow/schema/SurfaceFlowWorkspace.hpp"

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::surfaceFlow {

// Computes per-cell hydraulic heads eta_i = z_bed + h + V_tide / g, data-driven Arrhenius + Costa (2009)
// viscosities, Casulli (1990) + Huppert (1982) semi-implicit edge conductivities, and SPD system rows.
void assembleSurfaceFlowSystem(const SurfaceFlowGraph& graph, const SurfaceFlowState& state, double stepDurationSeconds,
                               const SurfaceFlowConfiguration& configuration, SurfaceFlowWorkspace& workspace,
                               core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::surfaceFlow
