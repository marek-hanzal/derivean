#include "planet/fn/DispatchRadiativeTimeJump.hpp"
#include "frame/fn/RewindGpuSimulationFrame.hpp"
#include "frame/fn/ApplyGpuReset.hpp"
#include "frame/fn/SimulationExecutionPlanDispatch.hpp"
#include "chronology/fn/CanonicalOrbitalWarpQuantum.hpp"
#include "planet/fn/AtmosphereTracerMacroGuard.hpp"
#include "planet/fn/DispatchPlanetRadiativeJump.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"
#include "world/type/SimulationWorldState.hpp"
#include <cmath>

namespace derivean::render::simulation {

double dispatchRadiativeTimeJumpOnResources(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    engine::world::SimulationWorldState& worldState,
    double jumpDeltaSeconds
) {
    if (resources.gpuDevice == nullptr || commandBuffer == nullptr ||
        !std::isfinite(jumpDeltaSeconds) || jumpDeltaSeconds <= 0.0) {
        return 0.0;
    }
    if (!capturePendingFrameSubmissionSnapshot(commandBuffer, resources, worldState) ||
        !applyPendingGpuResetsOnCommandBuffer(commandBuffer, resources, worldState)) {
        return jumpDeltaSeconds;
    }
    if (!synchronizeProductionSimulationPlan(resources, worldState.planetConfiguration) ||
        shouldBlockMacroRadiativeJumpForActiveAtmosphereTracer(resources, resources.executionPlan.toggleState)) {
        return jumpDeltaSeconds;
    }

    // Decompose into canonical deterministic macro-step quanta (#80, #83) so 1x(+10y), 10x(+1y),
    // and visible orbital time-warp execute the exact same sequence of canonical steps.
    const auto& orbitConfiguration = worldState.planetConfiguration.astronomyConfiguration;
    double remainingSeconds = jumpDeltaSeconds;
    while (remainingSeconds > 1.0e-9) {
        const auto stepStartClock = engine::world::resolveWorldSimulationClock(worldState);
        const double stepSeconds =
            derivean::simulation::astronomy::computeCanonicalMacroStepQuantumSeconds(
                orbitConfiguration, stepStartClock, remainingSeconds
            );
        if (!std::isfinite(stepSeconds) || stepSeconds <= 0.0) {
            break;
        }
        if (!dispatchPlanetRadiativeCoolingPass(commandBuffer, resources, worldState, stepStartClock, stepSeconds)) {
            break;
        }
        engine::world::advanceWorldSimulationClock(worldState, stepSeconds);
        ++worldState.completedSimulationSteps;
        remainingSeconds -= stepSeconds;
    }
    return remainingSeconds > 1.0e-9 ? remainingSeconds : 0.0;
}

} // namespace derivean::render::simulation
