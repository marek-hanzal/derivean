#pragma once

#include "surface-flow/schema/SurfaceFlowConfiguration.hpp"
#include "surface-flow/schema/SurfaceFlowGraph.hpp"
#include "surface-flow/schema/SurfaceFlowState.hpp"
#include "surface-flow/schema/SurfaceFlowWorkspace.hpp"

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::surfaceFlow {

struct SurfaceFlowThermalOutcome {
    double radiatedEnergyJoules = 0.0;
    double absorbedSolarEnergyJoules = 0.0;
    double substrateConductionEnergyJoules = 0.0;
    double netSolidifiedVolumeCubicMeters = 0.0;
    double boundaryMassFluxKilograms = 0.0;
    double boundaryThermalEnergyFluxJoules = 0.0;
    double initialTotalThermalEnergyJoules = 0.0;
    double finalTotalThermalEnergyJoules = 0.0;
    double finalMobileVolumeCubicMeters = 0.0;
    double finalTotalVolumeCubicMeters = 0.0;
    double finalTotalMassKilograms = 0.0;
};

// Advances conservative upwind thermal advection, viscous shear heating deposition (S11),
// implicit Backward-Euler surface cooling/heating, and conservative solidification/remelting.
[[nodiscard]] SurfaceFlowThermalOutcome evolveSurfaceFlowThermalsAndPhase(const SurfaceFlowGraph& graph,
                                                                          SurfaceFlowState& state,
                                                                          double stepDurationSeconds,
                                                                          const SurfaceFlowConfiguration& configuration,
                                                                          SurfaceFlowWorkspace& workspace,
                                                                          core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::surfaceFlow
