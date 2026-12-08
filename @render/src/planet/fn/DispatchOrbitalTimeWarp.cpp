#include "planet/fn/DispatchOrbitalTimeWarp.hpp"
#include "frame/fn/RewindGpuSimulationFrame.hpp"
#include "planet/mantle/fn/PlanetMantleDiffusionDispatch.hpp"

#include "frame/fn/ApplyGpuReset.hpp"
#include "chronology/fn/CanonicalOrbitalWarpQuantum.hpp"
#include "planet/fn/DispatchPlanetRadiativeJump.hpp"
#include "planet/fn/DispatchPlanetContinuum.hpp"
#include "surface/modification/fn/SurfaceLocalModificationPersistence.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"
#include "world/time/fn/OrbitalTimeWarp.hpp"
#include "world/type/SimulationWorldState.hpp"
#include <algorithm>
#include <cmath>

namespace derivean::render::simulation {

std::uint32_t dispatchOrbitalTimeWarpBudget(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState,
    double frameDeltaSeconds,
    std::uint32_t maxMacroStepsPerFrame
) {
    if (resources.gpuDevice == nullptr || commandBuffer == nullptr ||
        worldState.activeViewMode != engine::camera::ViewMode::OrbitalGlobe || maxMacroStepsPerFrame == 0U) {
        return 0U;
    }

    const double addedContinuousWarpSeconds =
        (!worldState.isSimulationPaused && worldState.orbitalWarpRateSecondsPerRealSecond > 0.0)
            ? (worldState.orbitalWarpRateSecondsPerRealSecond * std::clamp(frameDeltaSeconds, 0.0, 0.1))
            : 0.0;

    const double candidatePendingOrbitalWarpSeconds =
        worldState.pendingOrbitalWarpSeconds + addedContinuousWarpSeconds;
    if (candidatePendingOrbitalWarpSeconds <= 1.0e-9) {
        return 0U;
    }

    const double candidatePendingContinuousWarpSeconds =
        worldState.pendingContinuousOrbitalWarpSeconds + addedContinuousWarpSeconds;
    const bool candidateIsPendingOrbitalWarpGeological =
        worldState.isPendingOrbitalWarpGeological ||
        derivean::simulation::astronomy::isGeologicalWarpDurationSeconds(
            worldState.orbitalWarpRateSecondsPerRealSecond
        );

    // Check whether at least one canonical step is ready before touching GPU resets or capturing a
    // rollback snapshot. Both continuous warp rates and discrete geological jumps (>= 100 y, including
    // boundary-clamped remainders < 100 y) hold sub-quantum credits in pendingOrbitalWarpSeconds so
    // every executed step follows ONE strictly rate- and chunking-independent epoch schedule (#97, #107).
    const double firstStepSeconds =
        engine::world::computeReadyOrbitalWarpStepSeconds(
            worldState,
            candidatePendingOrbitalWarpSeconds,
            candidatePendingContinuousWarpSeconds,
            candidateIsPendingOrbitalWarpGeological
        );
    if (!std::isfinite(firstStepSeconds) || firstStepSeconds <= 0.0) {
        if (addedContinuousWarpSeconds > 0.0) {
            capturePendingFrameSubmissionSnapshot(commandBuffer, resources, persistence, worldState);
            worldState.pendingOrbitalWarpSeconds = candidatePendingOrbitalWarpSeconds;
            worldState.pendingContinuousOrbitalWarpSeconds = candidatePendingContinuousWarpSeconds;
            worldState.isPendingOrbitalWarpGeological = candidateIsPendingOrbitalWarpGeological;
        }
        return 0U;
    }

    // Capture pre-reset/pre-warp host clock/scheduler/epoch state and commit any pending reset before
    // encoding orbital warp passes so any upload or submission failure rolls back atomically (#91, #107, #134).
    capturePendingFrameSubmissionSnapshot(commandBuffer, resources, persistence, worldState);
    if (!applyPendingGpuResetsOnCommandBuffer(commandBuffer, resources, persistence, worldState)) {
        return 0U;
    }
    worldState.pendingOrbitalWarpSeconds = candidatePendingOrbitalWarpSeconds;
    worldState.pendingContinuousOrbitalWarpSeconds = candidatePendingContinuousWarpSeconds;
    worldState.isPendingOrbitalWarpGeological = candidateIsPendingOrbitalWarpGeological;

    // Express the frame allowance in full-grid diffusion passes on the default globe. On finer grids
    // each pass spends proportionally more. On coarser grids retain the cap on recorded passes.
    constexpr std::uint64_t referencePlanetCellCount = 40'962ULL;
    constexpr std::uint64_t maximumEquivalentDiffusionPassesPerFrame = 160ULL;
    constexpr std::uint64_t frameWorkLimit = maximumEquivalentDiffusionPassesPerFrame * referencePlanetCellCount;
    constexpr std::uint64_t radiativePassWeight = 4ULL;
    const std::uint64_t chargedCellCount = std::max<std::uint64_t>(referencePlanetCellCount, resources.planetCellCount);
    std::uint64_t recordedWork = 0ULL;
    std::uint32_t executedSteps = 0U;
    double stepSeconds = firstStepSeconds;
    while (executedSteps < maxMacroStepsPerFrame && std::isfinite(stepSeconds) && stepSeconds > 0.0) {
        const std::uint32_t diffusionPassCount =
            preparePlanetMantleDiffusionStages(resources, worldState.planetConfiguration, stepSeconds);
        const std::uint64_t stepWork = chargedCellCount * (radiativePassWeight + diffusionPassCount);
        // A whole canonical quantum is the minimum unit of progress, even on a grid where it alone
        // exceeds the allowance. Deferred quanta keep their duration and queued simulation time.
        if (executedSteps > 0U && recordedWork + stepWork > frameWorkLimit) {
            break;
        }
        recordedWork += stepWork;

        const auto stepStartClock = engine::world::resolveWorldSimulationClock(worldState);
        const double remainderSnapToleranceSeconds =
            derivean::simulation::astronomy::computeStepAlignmentToleranceSeconds(stepStartClock, stepSeconds);
        if (!dispatchPlanetRadiativeCoolingPass(commandBuffer, resources, worldState, stepStartClock, stepSeconds)) {
            break;
        }
        engine::world::advanceWorldSimulationClock(worldState, stepSeconds);
        worldState.completedSimulationSteps += 1ULL;
        const double remainingPendingSeconds = worldState.pendingOrbitalWarpSeconds - stepSeconds;
        if (remainingPendingSeconds <= remainderSnapToleranceSeconds) {
            worldState.pendingOrbitalWarpSeconds = 0.0;
            worldState.pendingContinuousOrbitalWarpSeconds = 0.0;
            worldState.isPendingOrbitalWarpGeological = false;
        } else {
            worldState.pendingOrbitalWarpSeconds = remainingPendingSeconds;
            // Spend explicitly queued time first. A paused jump leaves whole continuous credits queued.
            worldState.pendingContinuousOrbitalWarpSeconds =
                std::min(worldState.pendingContinuousOrbitalWarpSeconds, remainingPendingSeconds);
        }

        recordOrbitalMacroWarpStepForPersistentSites(persistence, stepStartClock, stepSeconds);
        ++executedSteps;

        if (executedSteps >= maxMacroStepsPerFrame || worldState.pendingOrbitalWarpSeconds <= 1.0e-9) {
            break;
        }
        stepSeconds = engine::world::computeReadyOrbitalWarpStepSeconds(
            worldState,
            worldState.pendingOrbitalWarpSeconds,
            worldState.pendingContinuousOrbitalWarpSeconds,
            worldState.isPendingOrbitalWarpGeological
        );
    }

    if (executedSteps > 0U) {
        worldState.orbitalMacroEpoch += 1ULL;
        resources.deferredPlanetReadbackRequested = true;
    }
    return executedSteps;
}

} // namespace derivean::render::simulation
