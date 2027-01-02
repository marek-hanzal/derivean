#pragma once

#include "surface-flow/schema/SurfaceFlowGraph.hpp"
#include "surface-flow/schema/SurfaceFlowState.hpp"
#include "surface-flow/schema/SurfaceFlowWorkspace.hpp"

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::surfaceFlow::detail {

struct SurfaceFlowAdvectionSummary {
    bool anyPassThroughCell = false;
    double boundaryMassFluxKilograms = 0.0;
    double boundaryThermalEnergyFluxJoules = 0.0;
    double initialTotalThermalEnergyJoules = 0.0;
};

void solveImplicitPassThroughAdvection(const SurfaceFlowGraph& graph, const SurfaceFlowState& state,
                                       SurfaceFlowWorkspace& workspace, core::WorkQueue* workQueue);

[[nodiscard]] SurfaceFlowAdvectionSummary advectSurfaceFlowMassAndThermalEnergy(const SurfaceFlowGraph& graph,
                                                                                SurfaceFlowState& state,
                                                                                SurfaceFlowWorkspace& workspace,
                                                                                core::WorkQueue* workQueue);

} // namespace derivean::simulation::surfaceFlow::detail
