#pragma once

#include "cooling-schedule/schema/CoolingStepCursor.hpp"

#include <algorithm>
#include <optional>
#include <stop_token>
#include <utility>

namespace derivean::simulation {

// Only whole scheduled steps become replay checkpoints. A query may read an
// additional shortened step without inserting it into subsequent history.
// A backward query requires a fresh session even if it is after the latest
// checkpoint, because a larger earlier request may have discovered a split.
template <typename Frame, typename EvaluateTrial, typename ReadFrame>
[[nodiscard]] auto sampleCoolingSchedule(CoolingStepCursor& checkpoint, Frame& confirmed, Frame& trial,
    double requestedSeconds, double firstStepSeconds, double stepGrowth,
    EvaluateTrial&& evaluateTrial, ReadFrame&& readFrame, std::stop_token stop)
    -> std::optional<decltype(readFrame(confirmed, requestedSeconds))> {
    if (stop.stop_requested() || requestedSeconds < checkpoint.latestRequestedSeconds) return std::nullopt;
    checkpoint.latestRequestedSeconds = requestedSeconds;
    auto cursor = checkpoint;
    std::optional<Frame> partial;
    while (cursor.ageSeconds < requestedSeconds) {
        const double remainingSeconds = requestedSeconds - cursor.ageSeconds;
        const double scheduledStep = std::min(cursor.nextStepLimitSeconds,
            std::max(firstStepSeconds, cursor.ageSeconds * stepGrowth));
        const bool sampling = partial.has_value() || remainingSeconds < scheduledStep;
        double step = std::min(remainingSeconds, scheduledStep);
        auto& current = partial ? *partial : confirmed;
        while (true) {
            if (stop.stop_requested() || cursor.ageSeconds + step <= cursor.ageSeconds) return std::nullopt;
            if (evaluateTrial(current, trial, step, cursor.ageSeconds, scheduledStep, sampling)) break;
            step *= 0.5;
        }
        if (stop.stop_requested()) return std::nullopt;
        if (sampling && step == remainingSeconds) return readFrame(trial, requestedSeconds);
        cursor.ageSeconds += step;
        cursor.nextStepLimitSeconds = step * (1.0 + stepGrowth);
        if (!sampling) {
            std::swap(confirmed, trial);
            checkpoint = cursor;
        } else if (partial) {
            std::swap(*partial, trial);
        } else {
            // A shortened trial generally succeeds. When it needed a retry,
            // keep the partial path separate until reaching the requested age.
            partial.emplace(std::move(trial));
        }
    }
    return readFrame(partial ? *partial : confirmed, requestedSeconds);
}

} // namespace derivean::simulation
