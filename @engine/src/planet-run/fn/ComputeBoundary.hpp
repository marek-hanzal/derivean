#pragma once
#include "planet-run/fn/AgeYears.hpp"
#include "planet-run/schema/RunStatus.hpp"
#include "work-queue/service/WorkQueue.hpp"
#include <limits>
#include <optional>
#include <stop_token>

namespace derivean::engine::planetRun {
template <class State> using BoundaryResult = std::expected<std::shared_ptr<const State>, std::string>;

// Only the worker runs this function. The caller must still check run identity before publication.
template <class State>
BoundaryResult<State> computeBoundary(auto& model, WorkQueue& queue, const RunStatus<State>& base,
                                      std::stop_token cancellation,
                                      const std::optional<simulation::time::ExactSeconds>& dayDuration,
                                      bool entering) try {
    namespace time = simulation::time;
    const auto& previous = base.snapshot;
    if (!previous) {
        auto initial = model.initialize(base.configuration, base.runIdentity, cancellation, queue);
        if (!initial) {
            return initial;
        }
        if (!*initial || !(*initial)->sample || !(*initial)->sample->matter || !(*initial)->sample->matter->fields ||
            (*initial)->sample->time != time::deepTimeBoundary(0, base.configuration.stepCount).value()) {
            return std::unexpected("Initialization did not publish a complete sample at step zero");
        }
        return initial;
    }

    const auto& sample = *previous->sample;
    if (entering) {
        const auto day = time::enterDayTime(sample.time);
        if (!day) {
            return std::unexpected("Cannot enter Day Time before the final Deep Time boundary");
        }
        auto next = sample;
        next.time = *day;
        auto state = std::make_shared<State>(*previous);
        state->sample = std::make_shared<const decltype(next)>(std::move(next));
        return state;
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
    auto result = model.advance(*previous, *prepared, queue);
    if (!result) {
        return result;
    }
    if (!*result || !(*result)->sample || !(*result)->sample->matter || !(*result)->sample->matter->fields ||
        (*result)->sample->matter->fields->revision != revision + 1 || (*result)->sample->time != prepared->after) {
        return std::unexpected("Missing publication of the next matter revision and exact clock");
    }
    return result;
} catch (const std::exception& failure) {
    return std::unexpected(failure.what());
} catch (...) {
    return std::unexpected("Unknown planet calculation failure");
}
} // namespace derivean::engine::planetRun
