#include "thermal/fn/DispatchRadiativeTimeJump.hpp"
#include "frame/fn/RewindGpuSimulationFrame.hpp"
#include "frame/fn/ApplyGpuReset.hpp"
#include "chronology/fn/CanonicalOrbitalWarpQuantum.hpp"
#include "replay/fn/CommittedSimulationEventLedger.hpp"
#include "planet/fn/DispatchPlanetRadiativeJump.hpp"
#include "surface/modification/fn/SurfaceLocalModificationPersistence.hpp"
#include "thermal/fn/SurfaceRadiativeCoolingDispatch.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"
#include "world/type/SimulationWorldState.hpp"
#include <algorithm>
#include <cmath>

namespace derivean::render::simulation {

double dispatchRadiativeTimeJumpOnResources(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState,
    double jumpDeltaSeconds
) {
    if (resources.gpuDevice == nullptr || commandBuffer == nullptr ||
        !std::isfinite(jumpDeltaSeconds) || jumpDeltaSeconds <= 0.0) {
        return 0.0;
    }
    capturePendingFrameSubmissionSnapshot(commandBuffer, resources, persistence, worldState);
    if (resources.failedSurfaceWriteCommandBuffer == commandBuffer) {
        return jumpDeltaSeconds;
    }
    if (!applyPendingGpuResetsOnCommandBuffer(commandBuffer, resources, persistence, worldState)) {
        return jumpDeltaSeconds;
    }

    const bool activeSurfaceIsCurrent = worldState.orbitalMacroEpoch == persistence.activeSurfaceBufferMacroEpoch;
    const bool hasUnsyncedLiveSurfaceShift =
        activeSurfaceIsCurrent &&
        !persistence.replayState.isActive &&
        (std::abs(worldState.pendingGpuShiftEastMeters) > 1.0e-6 ||
         std::abs(worldState.pendingGpuShiftNorthMeters) > 1.0e-6);
    const engine::voxel::SurfaceAnchor& committedSurfaceAnchor =
        hasUnsyncedLiveSurfaceShift ? persistence.activeRegionHistory.currentAnchor : worldState.surfaceAnchor;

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
        const double stepStartSeconds = derivean::simulation::time::toTotalSeconds(stepStartClock);
        engine::world::advanceWorldSimulationClock(worldState, stepSeconds);
        worldState.completedSimulationSteps += 1ULL;
        const CommittedSimulationEvent committedJumpEvent = appendCommittedSimulationEvent(
            persistence.committedSimulationEvents,
            CommittedSimulationEvent{stepStartSeconds, stepSeconds, true, stepStartClock}
        );

        const bool hasUninitializedSurfaceReset =
            worldState.requiresGpuSurfaceReset &&
            resources.surfaceResetDomainsInitializedAnchorGeneration != worldState.surfaceAnchorGeneration;
        if (activeSurfaceIsCurrent && !persistence.replayState.isActive && !hasUninitializedSurfaceReset) {
            dispatchSurfaceRadiativeCoolingPassWithClock(
                commandBuffer,
                resources,
                worldState,
                committedSurfaceAnchor,
                committedJumpEvent.startElapsedClock,
                committedJumpEvent.deltaSeconds
            );
            if (resources.failedSurfaceWriteCommandBuffer == commandBuffer) {
                return remainingSeconds;
            }
        }
        remainingSeconds -= stepSeconds;
    }
    return remainingSeconds > 1.0e-9 ? remainingSeconds : 0.0;
}

} // namespace derivean::render::simulation
