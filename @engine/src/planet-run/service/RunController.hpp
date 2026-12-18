// Cohesive deep-time PlanetRun worker controller (~260 lines): owns background simulation thread lifecycle,
// WorkQueue headroom policy, pause/step/seek coordination, and atomic snapshot publication.
#pragma once
#include "history/schema/CausalEventBatch.hpp"
#include "planet-run/fn/CheckConfiguration.hpp"
#include "planet-run/fn/ComputeBoundary.hpp"
#include "planet-run/schema/StepInput.hpp"
#include "threading/fn/ApplyThreadQualityOfService.hpp"
#include <algorithm>
#include <condition_variable>
#include <mutex>
#include <thread>

namespace derivean::engine::planetRun {
// Commands and boundary publication share a lock. No calculation, cancellation or join runs under it.
template <class Model> class RunController final {
  public:
    using State = typename Model::Snapshot;
    using Result = BoundaryResult<State>;

    explicit RunController(Model model = {})
        : model(std::move(model)), worker([this] {
              work();
          }) {
    }

    ~RunController() {
        {
            const std::lock_guard lock(mutex);
            closing = true;
        }
        cancellation.request_stop();
        changed.notify_one();
        // The last member joins before the model, queue and synchronization objects are destroyed.
    }

    RunController(const RunController&) = delete;
    RunController& operator=(const RunController&) = delete;

    [[nodiscard]] RunStatus<State> read() const {
        const std::lock_guard lock(mutex);
        return status;
    }

    [[nodiscard]] CommandResult start(Configuration configuration) {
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
            replaceStatus(next, replacement, replacementHistory);
        }
        replacement.request_stop();
        changed.notify_one();
        return {};
    }

    [[nodiscard]] CommandResult advance(const StepInput& steps) {
        if (steps.negative || steps.value == 0U) {
            return std::unexpected("Jump requires a positive step count");
        }
        const std::lock_guard lock(mutex);
        if (!status.snapshot) {
            return std::unexpected("No committed planet");
        }
        const auto target = simulation::time::deepTimeTarget(status.snapshot->sample->time, steps.value);
        if (!target) {
            return std::unexpected("Jump requires Deep Time");
        }
        return setTarget(*target);
    }

    [[nodiscard]] CommandResult runTo(const StepInput& targetStep) {
        if (targetStep.negative) {
            return std::unexpected("Target must be ahead of the committed step and within the step count");
        }
        const std::lock_guard lock(mutex);
        return setTarget(targetStep.value);
    }

    [[nodiscard]] CommandResult pause() {
        const std::lock_guard lock(mutex);
        if (status.phase != Phase::initializing && status.phase != Phase::running) {
            return std::unexpected("No active planet calculation to pause");
        }
        status.phase =
            computing || !status.snapshot || requestedMode || dayDuration ? Phase::pauseRequested : Phase::paused;
        return {};
    }

    [[nodiscard]] CommandResult resume() {
        const std::lock_guard lock(mutex);
        if (status.phase != Phase::failed &&
            (status.phase != Phase::paused || !status.snapshot ||
             status.snapshot->sample->time.mode != simulation::time::TimeMode::DeepTime ||
             status.snapshot->sample->time.step >= status.targetStep)) {
            return std::unexpected("No unfinished request to resume");
        }
        schedule();
        return {};
    }

    [[nodiscard]] CommandResult enterDayTime() {
        return requestTimeMode(simulation::time::TimeMode::DayTime);
    }

    [[nodiscard]] CommandResult returnToDeepTime() {
        return requestTimeMode(simulation::time::TimeMode::DeepTime);
    }

    [[nodiscard]] CommandResult advanceDayTime(simulation::time::ExactSeconds durationSeconds) {
        const std::lock_guard lock(mutex);
        // A shorter request can replace a failed interval at its unchanged committed start.
        if ((status.phase != Phase::paused && status.phase != Phase::failed) || !status.snapshot ||
            !simulation::time::prepareDayTimeSample(status.snapshot->sample->time, durationSeconds)) {
            return std::unexpected("A positive duration and an idle Day Time sample are required");
        }
        requestedMode.reset();
        dayDuration = durationSeconds;
        schedule();
        return {};
    }

    CommandResult advanceDayTime(std::floating_point auto) = delete;

    // Single-writer thread-safe commit of a Day-Time live causal event batch into the active run's PlanetRunHistory.
    // Rejects stale writes after run restart, refuses to entangle live events inside an active Deep-Time candidate
    // rollback, works while Deep-Time is paused, and atomically publishes the updated immutable HistoryView.
    [[nodiscard]] std::expected<simulation::history::CommittedEventBatchResult, std::string> commitLiveEventsBatch(
        std::uint64_t expectedRunIdentity, const simulation::history::CausalEventBatch& eventBatch) {
        const std::lock_guard lock(mutex);
        if (closing || !activeRunHistory || expectedRunIdentity == 0U || status.runIdentity != expectedRunIdentity) {
            return std::unexpected("Rejected stale live history event batch after planet run change");
        }
        if (computing || activeRunHistory->ledger.hasActiveCandidate()) {
            return std::unexpected("Cannot commit live history event batch while a planetary boundary candidate is "
                                   "active");
        }
        if (eventBatch.empty()) {
            return simulation::history::CommittedEventBatchResult{.publishSequence = publishSequence};
        }
        const std::uint64_t nextPublishSequence = publishSequence + 1U;
        auto committed =
            activeRunHistory->ledger.recordEventBatch(eventBatch, expectedRunIdentity, nextPublishSequence);
        if (!committed) {
            return std::unexpected(std::move(committed.error()));
        }
        publishSequence = nextPublishSequence;
        status.history = makeHistoryView(activeRunHistory, publishSequence);
        return committed;
    }

  private:
    // The caller owns retirement of the superseded status, history, and cancellation outside the lock.
    void replaceStatus(RunStatus<State>& next, std::stop_source& replacement,
                       std::shared_ptr<PlanetRunHistory>& nextHistory) {
        std::swap(status, next);
        std::swap(activeRunHistory, nextHistory);
        cancellation.swap(replacement);
        publishSequence = 0U;
        computing = false;
        requestedMode.reset();
        dayDuration.reset();
    }

    CommandResult requestTimeMode(simulation::time::TimeMode targetMode) {
        const std::lock_guard lock(mutex);
        if ((status.phase != Phase::paused && status.phase != Phase::failed) || !status.snapshot ||
            !transitionSampleTime(status.snapshot->sample->time, targetMode)) {
            return std::unexpected(targetMode == simulation::time::TimeMode::DayTime
                                       ? "Entering Day Time requires a paused Deep Time planet"
                                       : "Returning to Deep Time requires a paused Day Time planet");
        }
        dayDuration.reset();
        requestedMode = targetMode;
        schedule();
        return {};
    }

    CommandResult setTarget(std::uint64_t targetStep) {
        if (status.phase != Phase::paused && status.phase != Phase::failed) {
            return std::unexpected("Wait for a paused planet before changing the target");
        }
        if (!status.snapshot || status.snapshot->sample->time.mode != simulation::time::TimeMode::DeepTime) {
            return std::unexpected("A committed Deep Time sample is required");
        }
        if (targetStep <= status.snapshot->sample->time.step || targetStep > status.configuration.stepCount) {
            return std::unexpected("Target must be ahead of the committed step and within the step count");
        }
        requestedMode.reset();
        dayDuration.reset();
        status.targetStep = targetStep;
        schedule();
        return {};
    }

    void schedule() {
        status.error.clear();
        status.phase = status.snapshot ? Phase::running : Phase::initializing;
        changed.notify_one();
    }

    void work() {
        core::threading::applyCurrentThreadQualityOfService(deepTimeWorkerQualityOfService());
        for (;;) {
            std::unique_lock lock(mutex);
            changed.wait(lock, [this] {
                return closing || status.phase == Phase::initializing || status.phase == Phase::running ||
                       status.phase == Phase::pauseRequested;
            });
            if (closing) {
                return;
            }
            computing = true;
            const auto base = status;
            const auto token = cancellation.get_token();
            const auto duration = dayDuration;
            const auto transition = requestedMode;
            auto runHistory = activeRunHistory;
            const std::uint64_t nextPublishSequence = publishSequence + 1U;
            lock.unlock();

            if (runHistory) {
                runHistory->beginCandidate();
            }
            auto result =
                computeBoundary(model, queue, base, token, duration, transition, runHistory.get(), nextPublishSequence);
            lock.lock();
            if (!closing && status.runIdentity == base.runIdentity) {
                computing = false;
                if (!result) {
                    if (runHistory) {
                        runHistory->rollbackCandidate();
                    }
                    status.phase = Phase::failed;
                    status.error = std::move(result.error());
                } else {
                    if (runHistory) {
                        runHistory->commitCandidate();
                    }
                    publishSequence = nextPublishSequence;
                    status.snapshot = std::move(*result);
                    status.history = makeHistoryView(runHistory, publishSequence);
                    requestedMode.reset();
                    dayDuration.reset();
                    const std::uint64_t step = status.snapshot->sample->time.step;
                    status.targetStep = transition ? step : status.targetStep;
                    const bool reached = transition || duration || step >= status.targetStep;
                    status.phase = reached || status.phase == Phase::pauseRequested ? Phase::paused : Phase::running;
                }
            } else if (runHistory) {
                runHistory->rollbackCandidate();
            }
            // Release old or superseded snapshots outside the reader lock.
            lock.unlock();
        }
    }

    [[nodiscard]] static std::size_t computeWorkerThreadCount() noexcept {
        const auto hardwareConcurrency = static_cast<std::size_t>(std::thread::hardware_concurrency());
        // Reserve two hardware threads for the UI and Metal/render main loop while scaling Deep Time cleanly.
        const std::size_t reservedCount = hardwareConcurrency > 2U ? (hardwareConcurrency - 2U) : 1U;
        return std::clamp<std::size_t>(reservedCount, 2U, 10U);
    }

    [[nodiscard]] static constexpr core::threading::ThreadQualityOfService deepTimeWorkerQualityOfService() noexcept {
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

    Model model;
    core::WorkQueue queue{computeWorkerThreadCount(), deepTimeWorkerQualityOfService()};
    mutable std::mutex mutex;
    std::condition_variable changed;
    RunStatus<State> status;
    std::shared_ptr<PlanetRunHistory> activeRunHistory{};
    std::uint64_t publishSequence = 0U;
    std::stop_source cancellation;
    std::optional<simulation::time::ExactSeconds> dayDuration;
    std::optional<simulation::time::TimeMode> requestedMode;
    bool computing = false;
    bool closing = false;
    std::jthread worker;
};
} // namespace derivean::engine::planetRun
