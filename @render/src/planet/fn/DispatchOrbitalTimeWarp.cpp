#include "planet/fn/DispatchOrbitalTimeWarp.hpp"
#include "frame/fn/RewindGpuSimulationFrame.hpp"
#include "planet/mantle/fn/PlanetMantleDiffusionDispatch.hpp"

#include "frame/fn/ApplyGpuReset.hpp"
#include "frame/fn/SimulationExecutionPlanDispatch.hpp"
#include "chronology/fn/CanonicalOrbitalWarpQuantum.hpp"
#include "planet/fn/AtmosphereTracerMacroGuard.hpp"
#include "planet/fn/DispatchPlanetRadiativeJump.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"
#include "world/time/fn/OrbitalTimeWarp.hpp"
#include "world/type/SimulationWorldState.hpp"
#include <algorithm>

namespace derivean::render::simulation {

std::uint32_t dispatchOrbitalTimeWarpBudget(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    engine::world::SimulationWorldState& worldState,
    std::uint32_t maximumMacroStepsPerFrame
) {
    if (resources.gpuDevice == nullptr || commandBuffer == nullptr ||
        !engine::world::hasActiveOrbitalTimeWarpWork(worldState) || maximumMacroStepsPerFrame == 0U) {
        return 0U;
    }

    // Capture pre-reset/pre-warp host clock/scheduler/epoch state and commit any pending reset before
    // encoding orbital warp passes so any upload or submission failure rolls back atomically (#91, #107, #134).
    if (!capturePendingFrameSubmissionSnapshot(commandBuffer, resources, worldState) ||
        !applyPendingGpuResetsOnCommandBuffer(commandBuffer, resources, worldState)) {
        return 0U;
    }
    // Reject orbital macro time-warp without advancing confirmed time or discarding queued warp duration
    // while an airborne or pending atmospheric tracer requires dynamic advection (docs/world-authority.md).
    if (!synchronizeProductionSimulationPlan(resources, worldState.planetConfiguration) ||
        shouldBlockMacroRadiativeJumpForActiveAtmosphereTracer(resources, resources.executionPlan.toggleState)) {
        return 0U;
    }
    // Express the frame allowance in full-grid diffusion passes on the default globe. On finer grids
    // each pass spends proportionally more. On coarser grids retain the cap on recorded passes.
    constexpr std::uint64_t referencePlanetCellCount = 40'962ULL;
    constexpr std::uint64_t maximumEquivalentDiffusionPassesPerFrame = 160ULL;
    constexpr std::uint64_t frameWorkLimit = maximumEquivalentDiffusionPassesPerFrame * referencePlanetCellCount;
    constexpr std::uint64_t radiativePassWeight = 4ULL;
    const std::uint64_t chargedCellCount = std::max<std::uint64_t>(referencePlanetCellCount, resources.planetCellCount);
    std::uint64_t recordedWork = 0ULL;
    std::uint32_t executedSteps = 0U;
    while (executedSteps < maximumMacroStepsPerFrame && worldState.orbitalTimeJump) {
        const auto stepStartClock = engine::world::resolveWorldSimulationClock(worldState);
        const double remainingSeconds = engine::world::remainingOrbitalTimeJumpSeconds(worldState);
        const double stepSeconds = derivean::simulation::astronomy::computeCanonicalMacroStepQuantumSeconds(
            worldState.planetConfiguration.astronomyConfiguration, stepStartClock, remainingSeconds
        );
        if (stepSeconds <= 0.0) {
            break;
        }
        const std::uint32_t diffusionPassCount =
            preparePlanetMantleDiffusionStages(resources, worldState.planetConfiguration, stepSeconds);
        const std::uint64_t stepWork = chargedCellCount * (radiativePassWeight + diffusionPassCount);
        // A whole canonical quantum is the minimum unit of progress, even on a grid where it alone
        // exceeds the allowance. Deferred quanta keep their duration and queued simulation time.
        if (executedSteps > 0U && recordedWork + stepWork > frameWorkLimit) {
            break;
        }
        recordedWork += stepWork;

        if (!dispatchPlanetRadiativeCoolingPass(commandBuffer, resources, worldState, stepStartClock, stepSeconds)) {
            break;
        }
        if (stepSeconds == remainingSeconds) {
            engine::world::setWorldSimulationClock(worldState, worldState.orbitalTimeJump->targetClock);
            resources.gpuPlanetCommittedClock = worldState.elapsedSimulationClock;
            resources.gpuPlanetCommittedElapsedSeconds = worldState.elapsedSimulationSeconds;
            worldState.orbitalTimeJump.reset();
        } else {
            engine::world::advanceWorldSimulationClock(worldState, stepSeconds);
        }
        ++worldState.completedSimulationSteps;
        ++executedSteps;
    }

    if (executedSteps > 0U) {
        resources.pendingFrameSubmission.recordedOrbitalTimeJump = true;
        resources.deferredPlanetReadbackRequested = true;
    }
    return executedSteps;
}

} // namespace derivean::render::simulation
