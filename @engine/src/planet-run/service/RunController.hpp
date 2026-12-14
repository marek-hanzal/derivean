#pragma once
#include "planet-run/fn/AgeYears.hpp"
#include "planet-run/schema/RunStatus.hpp"
#include "work-queue/service/WorkQueue.hpp"
#include <condition_variable>
#include <mutex>
#include <optional>
#include <stop_token>
#include <thread>

namespace derivean::engine::planetRun {
using CommandResult = std::expected<void, std::string>;

template <class Model> class RunController final {
  public:
    using State = typename Model::Snapshot;
    using Result = std::expected<std::shared_ptr<const State>, std::string>;

    explicit RunController(Model model = {});
    ~RunController();
    RunController(const RunController&) = delete;
    RunController& operator=(const RunController&) = delete;

    [[nodiscard]] RunStatus<State> read() const;
    [[nodiscard]] CommandResult start(Configuration configuration);
    [[nodiscard]] CommandResult advance(std::uint64_t steps);
    [[nodiscard]] CommandResult runTo(std::uint64_t targetStep);
    [[nodiscard]] CommandResult pause();
    [[nodiscard]] CommandResult resume();
    [[nodiscard]] CommandResult enterDayTime();
    [[nodiscard]] CommandResult advanceDayTime(simulation::time::ExactSeconds durationSeconds);
    CommandResult advanceDayTime(std::floating_point auto) = delete;

  private:
    CommandResult setTarget(std::uint64_t targetStep);
    void schedule();
    void work();
    Result compute(const RunStatus<State>& base, std::stop_token cancellation,
                   const std::optional<simulation::time::ExactSeconds>& dayDuration, bool entering);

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
