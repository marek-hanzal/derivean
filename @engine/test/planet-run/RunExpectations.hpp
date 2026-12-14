#pragma once
#include "calculation-acceptance/Expect.hpp"
#include "planet-run/service/RunController.hpp"
#include <chrono>
#include <thread>

namespace derivean::engine::test::planetChecks {
using planetRun::Configuration;
using planetRun::Phase;
using simulation::time::ExactSeconds;
using simulation::time::TimeMode;

inline void accept(planetRun::CommandResult result) {
    if (!result) {
        throw std::runtime_error(result.error());
    }
}

inline void reject(const planetRun::CommandResult& result, std::string_view command) {
    require(!result && !result.error().empty(), std::format("{} must be rejected with a reason", command));
}

template <class Value> Value checked(std::expected<Value, std::string> result) {
    if (!result) {
        throw std::runtime_error(result.error());
    }
    return std::move(*result);
}

// Independent integer factors from the S03 contract in docs/intervals.md. No rounded ages enter a command.
inline void checkTime(const simulation::time::SampleTime& time, std::uint64_t step, std::uint64_t count,
                      TimeMode mode = TimeMode::DeepTime, unsigned ticks = 0) {
    const ExactSeconds seconds = ExactSeconds{4'568'000'000} * 31'557'600 * step / count + ExactSeconds{ticks, 128};
    const auto years = planetRun::ageYears(time);
    require(time.mode == mode && time.step == step && time.stepCount == count && time.elapsedSeconds == seconds &&
                years * 31'557'600 == seconds,
            std::format("step {}/{} at {} s, expected {}/{} at {} s in {}", time.step, time.stepCount,
                        time.elapsedSeconds.str(), step, count, seconds.str(),
                        mode == TimeMode::DeepTime ? "Deep Time" : "Day Time"));
}

template <class Run>
auto settled(const Run& run, Phase expected = Phase::paused, std::chrono::seconds timeout = std::chrono::seconds{10}) {
    const auto deadline = std::chrono::steady_clock::now() + timeout;
    for (;;) {
        auto status = run.read();
        if (status.phase == expected) {
            require((expected == Phase::failed && !status.error.empty()) ||
                        (status.error.empty() && status.snapshot && status.snapshot->runIdentity == status.runIdentity),
                    "settled status has no failure reason or no matching snapshot");
            return status;
        }
        if (status.phase == Phase::failed || status.phase == Phase::paused ||
            std::chrono::steady_clock::now() >= deadline) {
            throw std::runtime_error(std::format("run {} target {} stopped in phase {} instead of {} | {}",
                                                 status.runIdentity, status.targetStep, static_cast<int>(status.phase),
                                                 static_cast<int>(expected), status.error));
        }
        std::this_thread::sleep_for(std::chrono::milliseconds{1});
    }
}
} // namespace derivean::engine::test::planetChecks
