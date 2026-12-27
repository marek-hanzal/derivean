#include "planet-run/fn/RunControllerTransitions.hpp"

#include "planet-run/fn/ComputeBoundary.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"

#include <algorithm>
#include <thread>
#include <utility>

namespace derivean::engine::planetRun::detail {

std::size_t computeDeepTimeWorkerThreadCount() noexcept {
    const auto hardwareConcurrency = static_cast<std::size_t>(std::thread::hardware_concurrency());
    // Reserve sufficient P-core headroom for the UI, Metal/render main loop, and WindowServer.
    // Measured on 16-core Apple Silicon (12P+4E): L6 throughput saturates at 8 workers (548.7 ms/step vs
    // 548.6 ms/step at 10) while freeing 2 additional P-cores for uninterrupted UI responsiveness.
    const std::size_t reservedCount = hardwareConcurrency > 4U ? (hardwareConcurrency - 4U) : 2U;
    return std::clamp<std::size_t>(reservedCount, 2U, 8U);
}

core::threading::ThreadQualityOfService selectDeepTimeWorkerQualityOfService() noexcept {
#if defined(__APPLE__)
    // PerformanceCore maps to QOS_CLASS_USER_INITIATED on macOS: keeps full P-core throughput across sustained
    // multi-step runs (XNU demotes QOS_CLASS_UTILITY to E-cores after ~1 s, regressing steps ~4x) while remaining
    // strictly below the QOS_CLASS_USER_INTERACTIVE UI/Metal main thread.
    return core::threading::ThreadQualityOfService::PerformanceCore;
#else
    // Utility keeps Deep Time workers below the normal-priority UI thread on Windows/other hosts.
    return core::threading::ThreadQualityOfService::Utility;
#endif
}

bool isWorkerWakeablePhase(bool closing, Phase phase, std::size_t activeLiveCommitGuards) noexcept {
    if (closing) {
        return true;
    }
    if (activeLiveCommitGuards > 0U) {
        return false;
    }
    return phase == Phase::initializing || phase == Phase::running || phase == Phase::pauseRequested;
}

bool isBoundaryCandidateActiveLocked(const RunControllerControlState& controlState, Phase currentPhase) noexcept {
    return controlState.computing || currentPhase == Phase::initializing || isActivePlanetRunPhase(currentPhase) ||
           (controlState.activeRunHistory && controlState.activeRunHistory->ledger.hasActiveCandidate());
}

void swapRunControllerControlState(RunControllerControlState& controlState, std::stop_source& replacementCancellation,
                                   std::shared_ptr<PlanetRunHistory>& replacementHistory) noexcept {
    std::swap(controlState.activeRunHistory, replacementHistory);
    controlState.cancellation.swap(replacementCancellation);
    controlState.publishSequence = 0U;
    controlState.computing = false;
    controlState.requestedMode.reset();
    controlState.dayDuration.reset();
}

std::expected<std::uint64_t, std::string> validateDeepTimeJumpTarget(
    const StepInput& steps, const simulation::time::SampleTime* currentSampleTime) {
    if (currentSampleTime == nullptr) {
        return std::unexpected("No committed planet");
    }
    const auto target = simulation::time::deepTimeTarget(*currentSampleTime, steps.value);
    if (!target) {
        return std::unexpected("Jump requires Deep Time");
    }
    return *target;
}

std::expected<Phase, std::string> resolvePauseTargetPhase(const RunControllerControlState& controlState,
                                                          Phase currentPhase, bool hasSnapshot) {
    if (currentPhase != Phase::initializing && currentPhase != Phase::running) {
        return std::unexpected("No active planet calculation to pause");
    }
    const bool deferredPause = controlState.computing || !hasSnapshot || controlState.requestedMode.has_value() ||
                               controlState.dayDuration.has_value();
    return deferredPause ? Phase::pauseRequested : Phase::paused;
}

CommandResult validateResumeRunRequest(Phase currentPhase, const simulation::time::SampleTime* currentSampleTime,
                                       std::uint64_t targetStep) {
    if (currentPhase != Phase::failed &&
        (currentPhase != Phase::paused || currentSampleTime == nullptr ||
         currentSampleTime->mode != simulation::time::TimeMode::DeepTime || currentSampleTime->step >= targetStep)) {
        return std::unexpected("No unfinished request to resume");
    }
    return {};
}

CommandResult validateAdvanceDayTimeRequest(Phase currentPhase, const simulation::time::SampleTime* currentSampleTime,
                                            simulation::time::ExactSeconds durationSeconds) {
    // A shorter request can replace a failed interval at its unchanged committed start.
    if ((currentPhase != Phase::paused && currentPhase != Phase::failed) || currentSampleTime == nullptr ||
        !simulation::time::prepareDayTimeSample(*currentSampleTime, durationSeconds)) {
        return std::unexpected("A positive duration and an idle Day Time sample are required");
    }
    return {};
}

CommandResult validateTimeModeTransitionRequest(Phase currentPhase,
                                                const simulation::time::SampleTime* currentSampleTime,
                                                simulation::time::TimeMode targetMode) {
    if ((currentPhase != Phase::paused && currentPhase != Phase::failed) || currentSampleTime == nullptr ||
        !transitionSampleTime(*currentSampleTime, targetMode)) {
        return std::unexpected(targetMode == simulation::time::TimeMode::DayTime
                                   ? "Entering Day Time requires a paused Deep Time planet"
                                   : "Returning to Deep Time requires a paused Day Time planet");
    }
    return {};
}

CommandResult validateTargetStepRequest(Phase currentPhase, const simulation::time::SampleTime* currentSampleTime,
                                        std::uint64_t targetStep, std::uint64_t configuredStepCount) {
    if (currentPhase != Phase::paused && currentPhase != Phase::failed) {
        return std::unexpected("Wait for a paused planet before changing the target");
    }
    if (currentSampleTime == nullptr || currentSampleTime->mode != simulation::time::TimeMode::DeepTime) {
        return std::unexpected("A committed Deep Time sample is required");
    }
    if (targetStep <= currentSampleTime->step || targetStep > configuredStepCount) {
        return std::unexpected("Target must be ahead of the committed step and within the step count");
    }
    return {};
}

void commitBoundaryFailureLocked(RunControllerControlState& controlState, Phase& phaseOut, std::string& errorOut,
                                 const std::shared_ptr<PlanetRunHistory>& runHistory, std::string failureMessage) {
    controlState.computing = false;
    if (runHistory) {
        runHistory->rollbackCandidate();
    }
    phaseOut = Phase::failed;
    errorOut = std::move(failureMessage);
}

void commitBoundarySuccessLocked(RunControllerControlState& controlState, Phase& phaseInOut,
                                 std::uint64_t& targetStepInOut, HistoryView& historyOut,
                                 const std::shared_ptr<PlanetRunHistory>& runHistory, std::uint64_t nextPublishSequence,
                                 std::uint64_t committedStep, bool hadTransition, bool hadDayDuration) noexcept {
    controlState.computing = false;
    if (runHistory) {
        runHistory->commitCandidate();
    }
    controlState.publishSequence = nextPublishSequence;
    historyOut = makeHistoryView(runHistory, controlState.publishSequence);
    controlState.requestedMode.reset();
    controlState.dayDuration.reset();
    targetStepInOut = hadTransition ? committedStep : targetStepInOut;
    const bool reached = hadTransition || hadDayDuration || committedStep >= targetStepInOut;
    phaseInOut = reached || phaseInOut == Phase::pauseRequested ? Phase::paused : Phase::running;
}

std::expected<simulation::history::CommittedEventBatchResult, std::string> commitLiveEventsBatchLocked(
    RunControllerControlState& controlState, Phase currentPhase, std::uint64_t currentRunIdentity,
    HistoryView& historyOut, std::uint64_t expectedRunIdentity,
    const simulation::history::CausalEventBatch& eventBatch) {
    if (controlState.closing || !controlState.activeRunHistory || expectedRunIdentity == 0U ||
        currentRunIdentity != expectedRunIdentity) {
        return std::unexpected("Rejected stale live history event batch after planet run change");
    }
    // While an active LiveHistoryCommitGuard holds worker exclusion, computing and hasActiveCandidate are guaranteed
    // false even if another thread queues a future boundary step; unguarded callers must also see an idle phase.
    const bool boundaryCandidateBlocked =
        controlState.activeLiveCommitGuards > 0U
            ? (controlState.computing || controlState.activeRunHistory->ledger.hasActiveCandidate())
            : isBoundaryCandidateActiveLocked(controlState, currentPhase);
    if (boundaryCandidateBlocked) {
        return std::unexpected("Cannot commit live history event batch while a planetary boundary candidate is active");
    }
    if (eventBatch.empty()) {
        return simulation::history::CommittedEventBatchResult{.publishSequence = controlState.publishSequence};
    }
    const std::uint64_t nextPublishSequence = controlState.publishSequence + 1U;
    auto committed =
        controlState.activeRunHistory->ledger.recordEventBatch(eventBatch, expectedRunIdentity, nextPublishSequence);
    if (!committed) {
        return std::unexpected(std::move(committed.error()));
    }
    controlState.publishSequence = nextPublishSequence;
    historyOut = makeHistoryView(controlState.activeRunHistory, controlState.publishSequence);
    return committed;
}

} // namespace derivean::engine::planetRun::detail
