#pragma once
#include "planet-run/fn/CheckConfiguration.hpp"
#include "planet-run/fn/ComputeBoundary.hpp"
#include "planet-run/schema/StepInput.hpp"
#include <condition_variable>
#include <mutex>
#include <thread>

namespace derivean::engine::planetStorage {
template <class Model> class StorageController;
}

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
        RunStatus<State> next{0, configuration, configuration.targetStep, Phase::initializing, {}, {}};
        {
            const std::lock_guard lock(mutex);
            if (status.runIdentity == std::numeric_limits<std::uint64_t>::max()) {
                return std::unexpected("Planet run identity exhausted");
            }
            next.runIdentity = status.runIdentity + 1;
            replaceStatus(next, replacement);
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
        status.phase = computing || !status.snapshot || entering || dayDuration ? Phase::pauseRequested : Phase::paused;
        return {};
    }

    [[nodiscard]] CommandResult resume() {
        const std::lock_guard lock(mutex);
        if (status.phase != Phase::failed &&
            (status.phase != Phase::paused || status.snapshot->sample->time.step >= status.targetStep)) {
            return std::unexpected("No unfinished request to resume");
        }
        schedule();
        return {};
    }

    [[nodiscard]] CommandResult enterDayTime() {
        const std::lock_guard lock(mutex);
        if (status.phase != Phase::paused || !simulation::time::enterDayTime(status.snapshot->sample->time)) {
            return std::unexpected("Day Time requires the final paused Deep Time boundary");
        }
        entering = true;
        schedule();
        return {};
    }

    [[nodiscard]] CommandResult advanceDayTime(simulation::time::ExactSeconds durationSeconds) {
        const std::lock_guard lock(mutex);
        // A shorter request can replace a failed interval at its unchanged committed start.
        if ((status.phase != Phase::paused && status.phase != Phase::failed) || !status.snapshot ||
            !simulation::time::prepareDayTimeSample(status.snapshot->sample->time, durationSeconds)) {
            return std::unexpected("A positive duration and an idle Day Time sample are required");
        }
        dayDuration = std::move(durationSeconds);
        schedule();
        return {};
    }

    CommandResult advanceDayTime(std::floating_point auto) = delete;

  private:
    friend class planetStorage::StorageController<Model>;

    [[nodiscard]] std::uint64_t readIdentity() const {
        const std::lock_guard lock(mutex);
        return status.runIdentity;
    }

    CommandResult installRestored(std::uint64_t replacedIdentity, RunStatus<State>& restored,
                                  std::stop_source& replacement) {
        {
            const std::lock_guard lock(mutex);
            if (status.runIdentity != replacedIdentity) {
                return std::unexpected("A different planet was started before the load completed");
            }
            replaceStatus(restored, replacement);
        }
        changed.notify_one();
        return {};
    }

    // The caller owns retirement of the superseded status and cancellation outside the lock.
    void replaceStatus(RunStatus<State>& next, std::stop_source& replacement) {
        std::swap(status, next);
        cancellation.swap(replacement);
        computing = false;
        entering = false;
        dayDuration.reset();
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
            const auto transition = entering;
            lock.unlock();

            auto result = computeBoundary(model, queue, base, token, duration, transition);
            lock.lock();
            if (!closing && status.runIdentity == base.runIdentity) {
                computing = false;
                if (!result) {
                    status.phase = Phase::failed;
                    status.error = std::move(result.error());
                } else {
                    status.snapshot = std::move(*result);
                    entering = false;
                    dayDuration.reset();
                    const auto reached = status.snapshot->sample->time.step == status.targetStep;
                    status.phase = reached || status.phase == Phase::pauseRequested ? Phase::paused : Phase::running;
                }
            }
            // Release old or superseded snapshots outside the reader lock.
            lock.unlock();
        }
    }

    Model model;
    WorkQueue queue{4};
    mutable std::mutex mutex;
    std::condition_variable changed;
    RunStatus<State> status;
    std::stop_source cancellation;
    std::optional<simulation::time::ExactSeconds> dayDuration;
    bool entering = false;
    bool computing = false;
    bool closing = false;
    std::jthread worker;
};
} // namespace derivean::engine::planetRun
