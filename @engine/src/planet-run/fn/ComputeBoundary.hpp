#pragma once
#include "planet-run/fn/AgeYears.hpp"
#include "planet-run/schema/RunStatus.hpp"
#include "work-queue/service/WorkQueue.hpp"
#include <limits>
#include <optional>
#include <stop_token>

namespace derivean::engine::planetRun {
template <class State> using BoundaryResult = std::expected<std::shared_ptr<const State>, std::string>;

[[nodiscard]] inline std::expected<simulation::time::SampleTime, simulation::time::SampleTimeError>
transitionSampleTime(const simulation::time::SampleTime& time, simulation::time::TimeMode targetMode) noexcept {
    return targetMode == simulation::time::TimeMode::DayTime ? simulation::time::enterDayTime(time)
                                                             : simulation::time::returnToDeepTime(time);
}

template <class State>
BoundaryResult<State> verifyPublication(BoundaryResult<State> result, std::uint64_t runIdentity, std::uint64_t revision,
                                        const simulation::time::SampleTime& time) {
    if (!result) {
        return result;
    }
    const auto& state = *result;
    if (!state || state->runIdentity != runIdentity || !state->sample || !state->sample->matter ||
        !state->sample->matter->fields || state->sample->matter->fields->revision != revision ||
        state->sample->time != time) {
        return std::unexpected("Missing publication of the expected run, matter revision and exact clock");
    }
    return result;
}

// Only the worker runs this function. The caller must still check run identity before publication.
template <class State>
BoundaryResult<State> computeBoundary(auto& model, core::WorkQueue& queue, const RunStatus<State>& base,
                                      std::stop_token cancellation,
                                      const std::optional<simulation::time::ExactSeconds>& dayDuration,
                                      std::optional<simulation::time::TimeMode> requestedMode) try {
    namespace time = simulation::time;
    const auto& previous = base.snapshot;
    if (!previous) {
        return verifyPublication<State>(model.initialize(base.configuration, base.runIdentity, cancellation, queue),
                                        base.runIdentity, 1,
                                        time::deepTimeBoundary(0, base.configuration.stepCount).value());
    }

    const auto& sample = *previous->sample;
    if (requestedMode) {
        const auto transitioned = transitionSampleTime(sample.time, *requestedMode);
        if (!transitioned) {
            return std::unexpected(*requestedMode == time::TimeMode::DayTime
                                       ? "Cannot enter Day Time from this planet clock"
                                       : "Cannot return to Deep Time from this planet clock");
        }
        auto next = sample;
        next.time = *transitioned;
        auto committed = std::make_shared<const decltype(next)>(std::move(next));
        auto state = [&] {
            if constexpr (requires { State{*previous, committed}; }) {
                return std::make_shared<State>(*previous, std::move(committed));
            } else {
                auto copy = std::make_shared<State>(*previous);
                copy->sample = std::move(committed);
                return copy;
            }
        }();
        return verifyPublication<State>(std::move(state), base.runIdentity, sample.matter->fields->revision,
                                        *transitioned);
    }

    const auto prepared =
        dayDuration ? time::prepareDayTimeSample(sample.time, *dayDuration) : time::prepareDeepTimeSample(sample.time);
    if (!prepared) {
        return std::unexpected("Invalid physical interval for this sample");
    }
    const auto revision = sample.matter->fields->revision;
    if (revision == std::numeric_limits<std::uint64_t>::max()) {
        return std::unexpected("Matter revision exhausted");
    }
    return verifyPublication<State>(model.advance(*previous, *prepared, queue, cancellation), base.runIdentity,
                                    revision + 1, prepared->after);
} catch (const std::exception& failure) {
    return std::unexpected(failure.what());
} catch (...) {
    return std::unexpected("Unknown planet calculation failure");
}
} // namespace derivean::engine::planetRun
