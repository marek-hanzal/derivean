#include "world/time/fn/WorldSimulationClock.hpp"
#include "world/time/fn/OrbitalTimeWarp.hpp"
#include "world/type/SimulationWorldState.hpp"

#include "time/fn/SimulationClockOperations.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::world {

simulation::time::SimulationClock readWorldSimulationClock(const SimulationWorldState& worldState) noexcept {
    return simulation::time::resolveSynchronizedSimulationClock(
        worldState.elapsedSimulationClock,
        worldState.elapsedSimulationSeconds
    );
}

simulation::time::SimulationClock resolveWorldSimulationClock(SimulationWorldState& worldState) noexcept {
    const simulation::time::SimulationClock resolvedClock = readWorldSimulationClock(worldState);
    worldState.elapsedSimulationClock = resolvedClock;
    worldState.elapsedSimulationSeconds = simulation::time::toTotalSeconds(resolvedClock);
    return resolvedClock;
}

void setWorldSimulationClock(
    SimulationWorldState& worldState,
    const simulation::time::SimulationClock& simulationClock
) noexcept {
    const simulation::time::SimulationClock clampedClock =
        simulation::time::clampNonNegativeSimulationClock(simulationClock);
    worldState.elapsedSimulationClock = clampedClock;
    worldState.elapsedSimulationSeconds = simulation::time::toTotalSeconds(clampedClock);
}

void setWorldSimulationClockSeconds(
    SimulationWorldState& worldState,
    double epochSeconds,
    double localSeconds
) noexcept {
    setWorldSimulationClock(
        worldState,
        simulation::time::makeSimulationClock(epochSeconds, localSeconds)
    );
}

simulation::time::SimulationClock advanceWorldSimulationClock(
    SimulationWorldState& worldState,
    double deltaSeconds
) noexcept {
    const simulation::time::SimulationClock currentClock = resolveWorldSimulationClock(worldState);
    const simulation::time::SimulationClock updatedClock =
        simulation::time::advanceSimulationClock(currentClock, deltaSeconds);
    worldState.elapsedSimulationClock = updatedClock;
    worldState.elapsedSimulationSeconds = simulation::time::toTotalSeconds(updatedClock);
    return updatedClock;
}

double consumeFrameSimulationDeltaSeconds(
    SimulationWorldState& worldState,
    double frameDeltaSeconds
) noexcept {
    const bool executeSingleStep = worldState.pendingSingleStepCount > 0U;
    if (worldState.isSimulationPaused && !executeSingleStep) {
        return 0.0;
    }
    const double deltaSeconds = executeSingleStep
        ? (1.0 / 60.0)
        : std::clamp(frameDeltaSeconds, 0.001, 0.05);
    if (executeSingleStep) {
        worldState.pendingSingleStepCount -= 1U;
    }
    advanceWorldSimulationClock(worldState, deltaSeconds);
    worldState.completedSimulationSteps += 1ULL;
    return deltaSeconds;
}

void accumulateLiveSimulationTime(SimulationWorldState& worldState, double wallDeltaSeconds) noexcept {
    if (!worldState.isSimulationPaused && std::isfinite(wallDeltaSeconds) && wallDeltaSeconds > 0.0 &&
        !hasActiveOrbitalTimeWarpWork(worldState)) {
        worldState.microStepAccumulatorSeconds += wallDeltaSeconds;
    }
}

std::uint32_t consumeDeterministicMicroStepCount(
    SimulationWorldState& worldState,
    std::uint32_t maximumStepsPerFrame
) noexcept {
    if (maximumStepsPerFrame == 0U) {
        return 0U;
    }
    if (worldState.pendingSingleStepCount > 0U) {
        worldState.pendingSingleStepCount -= 1U;
        return 1U;
    }
    if (worldState.isSimulationPaused) {
        return 0U;
    }

    // Allow roundoff at a quantum boundary while staying below the desktop timer's nanosecond unit.
    constexpr double quantumBoundaryToleranceSeconds = 1.0e-12;
    std::uint32_t stepCount = 0U;
    while (stepCount < maximumStepsPerFrame &&
           worldState.microStepAccumulatorSeconds + quantumBoundaryToleranceSeconds >= kCanonicalMicroStepSeconds) {
        worldState.microStepAccumulatorSeconds =
            std::max(0.0, worldState.microStepAccumulatorSeconds - kCanonicalMicroStepSeconds);
        ++stepCount;
    }
    return stepCount;
}

} // namespace derivean::engine::world
