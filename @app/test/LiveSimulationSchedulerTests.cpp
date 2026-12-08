#include "LiveSimulationSchedulerTests.hpp"

#include "world/time/fn/WorldSimulationClock.hpp"
#include "world/time/fn/OrbitalTimeWarp.hpp"
#include "world/time/fn/CancelOrbitalTimeWarp.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <cmath>
#include <cstdio>

namespace derivean::application::test {

bool verifyLiveSimulationScheduler() {
    using namespace engine::world;
    auto submitFrame = [](SimulationWorldState& world, double wallSeconds) {
        accumulateLiveSimulationTime(world, wallSeconds);
        const auto stepCount = consumeDeterministicMicroStepCount(world);
        for (std::uint32_t stepIndex = 0; stepIndex < stepCount; ++stepIndex) {
            advanceWorldSimulationClock(world, kCanonicalMicroStepSeconds);
            ++world.completedSimulationSteps;
        }
        return stepCount;
    };

    SimulationWorldState normalCadence;
    SimulationWorldState slowCadence;
    SimulationWorldState afterStall;
    for (int frameIndex = 0; frameIndex < 600; ++frameIndex) {
        submitFrame(normalCadence, 1.0 / 60.0);
    }
    for (int frameIndex = 0; frameIndex < 100; ++frameIndex) {
        submitFrame(slowCadence, 0.1);
    }
    const std::uint64_t slowStepsBeforeRecovery = slowCadence.completedSimulationSteps;
    const double slowPendingSeconds = slowCadence.microStepAccumulatorSeconds;
    for (int frameIndex = 0; frameIndex < 100; ++frameIndex) {
        submitFrame(slowCadence, 1.0 / 60.0);
    }
    const auto stepsOnStalledFrame = submitFrame(afterStall, 0.250);
    for (int frameIndex = 0; frameIndex < 60; ++frameIndex) {
        submitFrame(afterStall, 1.0 / 60.0);
    }

    // Two intervals accrue without submission. Pause, a manual step and orbital warp leave that time intact.
    SimulationWorldState deferredSubmission;
    accumulateLiveSimulationTime(deferredSubmission, 2.0 * kCanonicalMicroStepSeconds);
    accumulateLiveSimulationTime(deferredSubmission, 0.5 * kCanonicalMicroStepSeconds);
    const double recordedLiveSeconds = deferredSubmission.microStepAccumulatorSeconds;
    deferredSubmission.isSimulationPaused = true;
    const auto pausedStepCount = submitFrame(deferredSubmission, 0.25);
    deferredSubmission.pendingSingleStepCount = 1U;
    const auto manualStepCount = submitFrame(deferredSubmission, 0.25);
    deferredSubmission.isSimulationPaused = false;
    queueOrbitalTimeWarpDuration(deferredSubmission, 86400.0);
    accumulateLiveSimulationTime(deferredSubmission, 0.25);
    const bool deferredTimeRetained = deferredSubmission.microStepAccumulatorSeconds == recordedLiveSeconds;
    cancelOrbitalTimeWarp(deferredSubmission);
    const auto resumedStepCount = submitFrame(deferredSubmission, 0.5 * kCanonicalMicroStepSeconds);

    SimulationWorldState nanosecondBoundary;
    const auto beforeBoundaryStepCount = submitFrame(nanosecondBoundary, 0.016666666);
    const auto afterBoundaryStepCount = submitFrame(nanosecondBoundary, 1.0e-9);

    constexpr double clockToleranceSeconds = 1.0e-12;
    const bool passed = normalCadence.completedSimulationSteps == 600U &&
        std::abs(normalCadence.elapsedSimulationSeconds - 10.0) < clockToleranceSeconds &&
        slowStepsBeforeRecovery == 400U &&
        std::abs(slowPendingSeconds + 400.0 / 60.0 - 10.0) < clockToleranceSeconds &&
        slowCadence.completedSimulationSteps == 700U &&
        std::abs(slowCadence.elapsedSimulationSeconds - 700.0 / 60.0) < clockToleranceSeconds &&
        stepsOnStalledFrame == 4U && afterStall.completedSimulationSteps == 75U &&
        std::abs(afterStall.elapsedSimulationSeconds - 1.25) < clockToleranceSeconds &&
        std::abs(recordedLiveSeconds - 2.5 / 60.0) < clockToleranceSeconds &&
        pausedStepCount == 0U && manualStepCount == 1U && deferredTimeRetained && resumedStepCount == 3U &&
        deferredSubmission.completedSimulationSteps == 4U &&
        beforeBoundaryStepCount == 0U && afterBoundaryStepCount == 1U;
    std::printf(
        "[test-gpu] #157 desktop live scheduler: 60FPS=%llu ticks | 10FPS=%llu ticks + %.6fs pending, recovered=%llu | "
        "250ms stall=%u ticks, recovered=%llu (%.6fs) | paused=%u manual=%u held=%d resumed=%u | "
        "ns boundary=%u/%u (%s)\n",
        static_cast<unsigned long long>(normalCadence.completedSimulationSteps),
        static_cast<unsigned long long>(slowStepsBeforeRecovery),
        slowPendingSeconds,
        static_cast<unsigned long long>(slowCadence.completedSimulationSteps),
        stepsOnStalledFrame,
        static_cast<unsigned long long>(afterStall.completedSimulationSteps),
        afterStall.elapsedSimulationSeconds,
        pausedStepCount,
        manualStepCount,
        deferredTimeRetained,
        resumedStepCount,
        beforeBoundaryStepCount,
        afterBoundaryStepCount,
        passed ? "PASS" : "FAIL"
    );
    return passed;
}

} // namespace derivean::application::test
