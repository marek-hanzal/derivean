// Cohesive single-mutex RunController<Model> template owner (378 lines): lifecycle, commands, archive restore,
// worker loop, checkpoint observer dispatch, and scoped live-history commit exclusion. No calculation, cancellation,
// or join runs under the mutex. Non-trivial member bodies live out-of-class (non-inline) so extern template class
// RunController<PlanetModel> suppresses duplicate instantiations across application and test translation units.
#pragma once

#include "concurrency/constant/ConcurrencyConstants.hpp"
#include "history/schema/CausalEventBatch.hpp"
#include "planet-run/fn/CheckConfiguration.hpp"
#include "planet-run/fn/ComputeBoundary.hpp"
#include "planet-run/fn/RunControllerTransitions.hpp"
#include "planet-run/schema/RunControllerControlState.hpp"
#include "planet-run/schema/StepInput.hpp"
#include "planet-run/service/LiveHistoryCommitGuard.hpp"
#include "scratch-memory/fn/ReleaseSimulationScratchMemory.hpp"
#include "threading/fn/ApplyThreadQualityOfService.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <atomic>
#include <concepts>
#include <condition_variable>
#include <cstdint>
#include <functional>
#include <limits>
#include <memory>
#include <mutex>
#include <stop_token>
#include <thread>
#include <utility>

namespace derivean::engine::planetRun {

template <class Model> class RunController final {
  public:
    using State = typename Model::Snapshot;
    using Result = BoundaryResult<State>;
    using SnapshotCommittedObserver = std::function<void(
        std::uint64_t, const Configuration&, const std::shared_ptr<const State>&, const std::shared_ptr<const State>&)>;

    explicit RunController(Model model = {});
    ~RunController();

    RunController(const RunController&) = delete;
    RunController& operator=(const RunController&) = delete;

    [[nodiscard]] RunStatus<State> read() const;

    // Returns true while the background worker is initializing, computing, or holding an open boundary candidate.
    [[nodiscard]] bool isBoundaryCandidateActive() const noexcept;

    // Non-blockingly acquires scoped worker exclusion for Day-Time live hazard mutations + history commits.
    // Returns a disengaged guard if a planetary boundary candidate is already active or pending.
    [[nodiscard]] LiveHistoryCommitGuard tryAcquireLiveHistoryCommitGuard();

    void setSnapshotCommittedObserver(SnapshotCommittedObserver observer);

    [[nodiscard]] CommandResult restore(Configuration configuration, const std::shared_ptr<const State>& snapshot,
                                        std::optional<std::uint64_t> requestedTargetStep = std::nullopt,
                                        std::optional<planetInterval::Revision> origin = std::nullopt);
    [[nodiscard]] CommandResult start(Configuration configuration);
    [[nodiscard]] CommandResult advance(const StepInput& steps);
    [[nodiscard]] CommandResult runTo(const StepInput& targetStep);
    [[nodiscard]] CommandResult pause();
    [[nodiscard]] CommandResult resume();
    [[nodiscard]] CommandResult enterDayTime();
    [[nodiscard]] CommandResult returnToDeepTime();
    [[nodiscard]] CommandResult advanceDayTime(simulation::time::ExactSeconds durationSeconds);
    CommandResult advanceDayTime(std::floating_point auto) = delete;

    // Single-writer thread-safe commit of a Day-Time live causal event batch into the active run's PlanetRunHistory.
    [[nodiscard]] std::expected<simulation::history::CommittedEventBatchResult, std::string> commitLiveEventsBatch(
        std::uint64_t expectedRunIdentity, const simulation::history::CausalEventBatch& eventBatch);

  private:
    static void releaseLiveHistoryCommitGuardCallback(void* rawOwner) noexcept;
    void refreshBoundaryCandidateShadowLocked() noexcept;
    [[nodiscard]] const simulation::time::SampleTime* currentSampleTimeLocked() const noexcept;
    CommandResult requestTimeMode(simulation::time::TimeMode targetMode);
    CommandResult setTarget(std::uint64_t targetStep);
    void schedule();
    void work();

    Model model;
    core::WorkQueue queue{detail::computeDeepTimeWorkerThreadCount(), detail::selectDeepTimeWorkerQualityOfService()};
    alignas(concurrency::cacheLineAlignmentBytes) mutable std::mutex mutex;
    std::condition_variable changed;
    RunStatus<State> status;
    RunControllerControlState control{};
    SnapshotCommittedObserver snapshotCommittedObserver{};
    // Lock-free shadow of isBoundaryCandidateActiveLocked isolated on its own 128-byte Apple Silicon cache line.
    alignas(concurrency::cacheLineAlignmentBytes) std::atomic<bool> boundaryCandidateActiveShadow_{false};
    std::jthread worker;
};

template <class Model>
RunController<Model>::RunController(Model initialModel)
    : model(std::move(initialModel)), worker([this] {
          work();
      }) {
}

template <class Model> RunController<Model>::~RunController() {
    {
        const std::lock_guard lock(mutex);
        control.closing = true;
    }
    control.cancellation.request_stop();
    changed.notify_one();
    // The last member joins before the model, queue and synchronization objects are destroyed.
}

template <class Model> RunStatus<typename Model::Snapshot> RunController<Model>::read() const {
    const std::lock_guard lock(mutex);
    return status;
}

template <class Model> bool RunController<Model>::isBoundaryCandidateActive() const noexcept {
    return boundaryCandidateActiveShadow_.load(std::memory_order_acquire);
}

template <class Model> void RunController<Model>::refreshBoundaryCandidateShadowLocked() noexcept {
    boundaryCandidateActiveShadow_.store(detail::isBoundaryCandidateActiveLocked(control, status.phase),
                                         std::memory_order_release);
}

template <class Model> LiveHistoryCommitGuard RunController<Model>::tryAcquireLiveHistoryCommitGuard() {
    const std::lock_guard lock(mutex);
    if (control.closing || detail::isBoundaryCandidateActiveLocked(control, status.phase)) {
        return {};
    }
    ++control.activeLiveCommitGuards;
    return LiveHistoryCommitGuard{this, &releaseLiveHistoryCommitGuardCallback};
}

template <class Model> void RunController<Model>::setSnapshotCommittedObserver(SnapshotCommittedObserver observer) {
    const std::lock_guard lock(mutex);
    snapshotCommittedObserver = std::move(observer);
}

template <class Model>
CommandResult RunController<Model>::restore(Configuration configuration, const std::shared_ptr<const State>& snapshot,
                                            std::optional<std::uint64_t> requestedTargetStep,
                                            std::optional<planetInterval::Revision> origin) {
    if (auto valid = checkConfiguration(configuration); !valid) {
        return valid;
    }
    if (!snapshot || !snapshot->sample) {
        return std::unexpected("Cannot restore empty planet snapshot");
    }
    std::stop_source replacement;
    auto replacementHistory = std::make_shared<PlanetRunHistory>();
    const std::uint64_t currentStep = snapshot->sample->time.step;
    const std::uint64_t restoredTargetStep =
        std::clamp(requestedTargetStep.value_or(currentStep), currentStep, configuration.stepCount);
    RunStatus<State> next{0, configuration, restoredTargetStep, Phase::paused, {}, {}, origin, {}};
    {
        const std::lock_guard lock(mutex);
        if (status.runIdentity == std::numeric_limits<std::uint64_t>::max()) {
            return std::unexpected("Planet run identity exhausted");
        }
        next.runIdentity = status.runIdentity + 1;
        auto reboundSnapshot = std::make_shared<State>(*snapshot);
        reboundSnapshot->runIdentity = next.runIdentity;
        next.snapshot = std::move(reboundSnapshot);
        replacementHistory->runIdentifier = next.runIdentity;
        next.history = makeHistoryView(replacementHistory, 0U);
        std::swap(status, next);
        detail::swapRunControllerControlState(control, replacement, replacementHistory);
        refreshBoundaryCandidateShadowLocked();
    }
    replacement.request_stop();
    changed.notify_one();
    return {};
}

template <class Model> CommandResult RunController<Model>::start(Configuration configuration) {
    if (auto valid = checkConfiguration(configuration); !valid) {
        return valid;
    }
    std::stop_source replacement;
    auto replacementHistory = std::make_shared<PlanetRunHistory>();
    RunStatus<State> next{0, configuration, configuration.targetStep, Phase::initializing, {}, {}};
    {
        const std::lock_guard lock(mutex);
        if (status.runIdentity == std::numeric_limits<std::uint64_t>::max()) {
            return std::unexpected("Planet run identity exhausted");
        }
        next.runIdentity = status.runIdentity + 1;
        replacementHistory->runIdentifier = next.runIdentity;
        next.history = makeHistoryView(replacementHistory, 0U);
        std::swap(status, next);
        detail::swapRunControllerControlState(control, replacement, replacementHistory);
        refreshBoundaryCandidateShadowLocked();
    }
    replacement.request_stop();
    changed.notify_one();
    return {};
}

template <class Model> CommandResult RunController<Model>::advance(const StepInput& steps) {
    if (steps.negative || steps.value == 0U) {
        return std::unexpected("Jump requires a positive step count");
    }
    const std::lock_guard lock(mutex);
    const auto target = detail::validateDeepTimeJumpTarget(steps, currentSampleTimeLocked());
    return target ? setTarget(*target) : std::unexpected(target.error());
}

template <class Model> CommandResult RunController<Model>::runTo(const StepInput& targetStep) {
    if (targetStep.negative) {
        return std::unexpected("Target must be ahead of the committed step and within the step count");
    }
    const std::lock_guard lock(mutex);
    return setTarget(targetStep.value);
}

template <class Model> CommandResult RunController<Model>::pause() {
    const std::lock_guard lock(mutex);
    const auto nextPhase = detail::resolvePauseTargetPhase(control, status.phase, static_cast<bool>(status.snapshot));
    if (!nextPhase) {
        return std::unexpected(nextPhase.error());
    }
    status.phase = *nextPhase;
    refreshBoundaryCandidateShadowLocked();
    return {};
}

template <class Model> CommandResult RunController<Model>::resume() {
    const std::lock_guard lock(mutex);
    if (auto valid = detail::validateResumeRunRequest(status.phase, currentSampleTimeLocked(), status.targetStep);
        !valid) {
        return valid;
    }
    schedule();
    return {};
}

template <class Model> CommandResult RunController<Model>::enterDayTime() {
    return requestTimeMode(simulation::time::TimeMode::DayTime);
}

template <class Model> CommandResult RunController<Model>::returnToDeepTime() {
    return requestTimeMode(simulation::time::TimeMode::DeepTime);
}

template <class Model>
CommandResult RunController<Model>::advanceDayTime(simulation::time::ExactSeconds durationSeconds) {
    const std::lock_guard lock(mutex);
    if (auto valid = detail::validateAdvanceDayTimeRequest(status.phase, currentSampleTimeLocked(), durationSeconds);
        !valid) {
        return valid;
    }
    control.requestedMode.reset();
    control.dayDuration = durationSeconds;
    schedule();
    return {};
}

template <class Model>
std::expected<simulation::history::CommittedEventBatchResult, std::string> RunController<Model>::commitLiveEventsBatch(
    std::uint64_t expectedRunIdentity, const simulation::history::CausalEventBatch& eventBatch) {
    const std::lock_guard lock(mutex);
    return detail::commitLiveEventsBatchLocked(control, status.phase, status.runIdentity, status.history,
                                               expectedRunIdentity, eventBatch);
}

template <class Model> void RunController<Model>::releaseLiveHistoryCommitGuardCallback(void* rawOwner) noexcept {
    auto* self = static_cast<RunController*>(rawOwner);
    bool shouldNotify = false;
    try {
        const std::lock_guard lock(self->mutex);
        if (self->control.activeLiveCommitGuards > 0U) {
            --self->control.activeLiveCommitGuards;
            shouldNotify = self->control.activeLiveCommitGuards == 0U &&
                           detail::isWorkerWakeablePhase(self->control.closing, self->status.phase, 0U);
        }
    } catch (...) {
        return;
    }
    if (shouldNotify) {
        self->changed.notify_one();
    }
}

template <class Model>
const simulation::time::SampleTime* RunController<Model>::currentSampleTimeLocked() const noexcept {
    return status.snapshot ? &status.snapshot->sample->time : nullptr;
}

template <class Model> CommandResult RunController<Model>::requestTimeMode(simulation::time::TimeMode targetMode) {
    const std::lock_guard lock(mutex);
    if (auto valid = detail::validateTimeModeTransitionRequest(status.phase, currentSampleTimeLocked(), targetMode);
        !valid) {
        return valid;
    }
    control.dayDuration.reset();
    control.requestedMode = targetMode;
    schedule();
    return {};
}

template <class Model> CommandResult RunController<Model>::setTarget(std::uint64_t targetStep) {
    if (auto valid = detail::validateTargetStepRequest(status.phase, currentSampleTimeLocked(), targetStep,
                                                       status.configuration.stepCount);
        !valid) {
        return valid;
    }
    control.requestedMode.reset();
    control.dayDuration.reset();
    status.targetStep = targetStep;
    schedule();
    return {};
}

template <class Model> void RunController<Model>::schedule() {
    status.error.clear();
    status.phase = status.snapshot ? Phase::running : Phase::initializing;
    refreshBoundaryCandidateShadowLocked();
    changed.notify_one();
}

template <class Model> void RunController<Model>::work() {
    core::threading::applyCurrentThreadQualityOfService(detail::selectDeepTimeWorkerQualityOfService());
    for (;;) {
        std::unique_lock lock(mutex);
        changed.wait(lock, [this] {
            return detail::isWorkerWakeablePhase(control.closing, status.phase, control.activeLiveCommitGuards);
        });
        if (control.closing) {
            return;
        }
        control.computing = true;
        refreshBoundaryCandidateShadowLocked();
        const auto base = status;
        const auto token = control.cancellation.get_token();
        const auto duration = control.dayDuration;
        const auto transition = control.requestedMode;
        auto runHistory = control.activeRunHistory;
        const std::uint64_t nextPublishSequence = control.publishSequence + 1U;
        lock.unlock();

        if (runHistory) {
            runHistory->beginCandidate();
        }
        auto result =
            computeBoundary(model, queue, base, token, duration, transition, runHistory.get(), nextPublishSequence);
        SnapshotCommittedObserver observer;
        std::shared_ptr<const State> committedSnapshot;
        lock.lock();
        if (!control.closing && status.runIdentity == base.runIdentity) {
            if (!result) {
                detail::commitBoundaryFailureLocked(control, status.phase, status.error, runHistory,
                                                    std::move(result.error()));
            } else {
                status.snapshot = std::move(*result);
                committedSnapshot = status.snapshot;
                observer = snapshotCommittedObserver;
                detail::commitBoundarySuccessLocked(control, status.phase, status.targetStep, status.history,
                                                    runHistory, nextPublishSequence, status.snapshot->sample->time.step,
                                                    transition.has_value(), duration.has_value());
            }
            refreshBoundaryCandidateShadowLocked();
        } else if (runHistory) {
            runHistory->rollbackCandidate();
        }
        // Release old or superseded snapshots and notify observers outside the reader lock.
        lock.unlock();
        if (transition == simulation::time::TimeMode::DayTime && committedSnapshot) {
            simulation::scratchMemory::releaseSimulationScratchMemory(&queue);
        }
        if (observer && committedSnapshot) {
            observer(base.runIdentity, base.configuration, base.snapshot, committedSnapshot);
        }
    }
}

} // namespace derivean::engine::planetRun
