#include "surface-session/SurfaceSessionLifecycleTests.hpp"
#include "surface-session/SurfaceSessionTestHelpers.hpp"

#include "surface-session/fn/AdvanceSurfaceTimeTransition.hpp"
#include "surface-session/fn/BeginSurfaceTimeTransition.hpp"
#include "worker-pool/service/SharedUtilityWorkQueue.hpp"

#include <chrono>
#include <cmath>
#include <cstdio>

namespace derivean::engine::test::detail {

bool verifyNonBlockingAsynchronousTimeTransitionsAndUtilityQueue() {
    using namespace derivean::engine::planetRun;
    using namespace derivean::engine::surfaceBolides;
    using namespace derivean::engine::surfaceSession;

    const std::int64_t baseElapsedSeconds = 100'000'000LL * 31'557'600LL;
    const auto deepSnapshot =
        buildColdDryPlanetSnapshot(1U, 10U,
                                   simulation::time::SampleTime{simulation::time::TimeMode::DeepTime, 10U, 100U,
                                                                simulation::time::ExactSeconds{baseElapsedSeconds}});
    const auto daySnapshot =
        buildColdDryPlanetSnapshot(1U, 10U,
                                   simulation::time::SampleTime{simulation::time::TimeMode::DayTime, 10U, 100U,
                                                                simulation::time::ExactSeconds{baseElapsedSeconds}});
    const auto jumpedSnapshot = buildColdDryPlanetSnapshot(
        1U, 11U,
        simulation::time::SampleTime{simulation::time::TimeMode::DayTime, 10U, 100U,
                                     simulation::time::ExactSeconds{baseElapsedSeconds + 901LL}});
    if (!deepSnapshot || !daySnapshot || !jumpedSnapshot) {
        return false;
    }

    MockBoundaryController controller{};
    controller.status.runIdentity = 1U;
    controller.status.phase = Phase::running;
    controller.status.snapshot = deepSnapshot;

    double localElapsedSeconds = 1.25;
    const auto synchronizeBeforeJump = [&](const Snapshot&) {
    };
    const auto readLocalElapsed = [&]() noexcept {
        return localElapsedSeconds;
    };

    const auto startClock = std::chrono::steady_clock::now();
    SurfaceTimeTransitionRequest jumpRequest{};
    auto started =
        beginDayTimeJumpTransition(jumpRequest, controller, 900, synchronizeBeforeJump, readLocalElapsed, startClock);
    const double beginElapsedMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - startClock).count();
    if (!started || jumpRequest.stage != SurfaceTimeTransitionStage::WaitingForPause ||
        controller.pauseCallCount != 1U || beginElapsedMilliseconds > 50.0) {
        std::fprintf(stderr, "[FAIL] SurfaceSessionLifecycle: DayTime jump did not start non-blockingly\n");
        return false;
    }

    controller.status.phase = Phase::paused;
    auto stepAfterPause = advanceSurfaceTimeTransition(jumpRequest, controller, true, synchronizeBeforeJump,
                                                       readLocalElapsed, startClock + std::chrono::milliseconds(10));
    if (!stepAfterPause.stateChanged || jumpRequest.stage != SurfaceTimeTransitionStage::WaitingForDayTimeMode ||
        controller.enterDayTimeCallCount != 1U) {
        std::fprintf(stderr, "[FAIL] SurfaceSessionLifecycle: transition did not enter DayTime after pause\n");
        return false;
    }

    controller.status.phase = Phase::paused;
    controller.status.snapshot = daySnapshot;
    auto stepAfterDayMode = advanceSurfaceTimeTransition(jumpRequest, controller, true, synchronizeBeforeJump,
                                                         readLocalElapsed, startClock + std::chrono::milliseconds(20));
    if (!stepAfterDayMode.stateChanged || jumpRequest.stage != SurfaceTimeTransitionStage::WaitingForDayTimeAdvance ||
        controller.advanceDayTimeCallCount != 1U || controller.lastAdvanceDayTimeSeconds != 901 ||
        std::abs(jumpRequest.targetSubSecondRemainder - 0.25) > 1.0e-6) {
        std::fprintf(stderr, "[FAIL] SurfaceSessionLifecycle: transition miscalculated DayTime jump duration\n");
        return false;
    }

    controller.status.phase = Phase::paused;
    controller.status.snapshot = jumpedSnapshot;
    auto stepAfterAdvance = advanceSurfaceTimeTransition(jumpRequest, controller, true, synchronizeBeforeJump,
                                                         readLocalElapsed, startClock + std::chrono::milliseconds(30));
    if (!stepAfterAdvance.readyToFinalize || jumpRequest.stage != SurfaceTimeTransitionStage::ReadyToFinalize) {
        std::fprintf(stderr, "[FAIL] SurfaceSessionLifecycle: DayTime transition did not reach ReadyToFinalize\n");
        return false;
    }

    SurfaceTimeTransitionRequest watchRequest{};
    UpcomingBolideForecast nearForecast{};
    nearForecast.eventIdentifier = 888U;
    nearForecast.impactTimestamp = ExactBolideTimestamp{baseElapsedSeconds + 901LL + 20LL, 0.0};
    auto startedWatch = beginWatchBolideTransition(watchRequest, controller, nearForecast, true, 0.25, startClock);
    if (!startedWatch || !startedWatch->readyToFinalize ||
        watchRequest.stage != SurfaceTimeTransitionStage::ReadyToFinalize) {
        std::fprintf(stderr, "[FAIL] SurfaceSessionLifecycle: immediate T-20s bolide watch failed to finalize\n");
        return false;
    }

    core::WorkQueue* firstQueuePointer = nullptr;
    {
        auto firstLease = workerPool::tryAcquireSharedUtilityWorkQueueLease();
        firstQueuePointer = firstLease.workQueue();
        auto contendedLease = workerPool::tryAcquireSharedUtilityWorkQueueLease();
        if (firstQueuePointer == nullptr || contendedLease.workQueue() != nullptr) {
            std::fprintf(stderr, "[FAIL] SurfaceSessionLifecycle: shared utility WorkQueue lease contract violated\n");
            return false;
        }
    }
    auto secondLease = workerPool::tryAcquireSharedUtilityWorkQueueLease();
    if (secondLease.workQueue() != firstQueuePointer) {
        std::fprintf(stderr, "[FAIL] SurfaceSessionLifecycle: shared utility WorkQueue did not reuse single pool\n");
        return false;
    }
    return true;
}

} // namespace derivean::engine::test::detail
