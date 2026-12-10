#pragma once

#include "cooling-schedule/schema/CoolingStepCursor.hpp"

#include <algorithm>
#include <optional>
#include <stop_token>
#include <utility>

namespace derivean::simulation {

// Only accepted canonical steps become replay checkpoints. A shortened read
// cannot change their endpoints, including endpoints created by retry halving.
template <typename Frame, typename EvaluateTrial, typename ReadFrame>
[[nodiscard]] auto sampleCoolingSchedule(CoolingStepCursor& checkpoint, Frame& confirmed, Frame& trial,
                                         double requestedSeconds, double firstStepSeconds, double stepGrowth,
                                         EvaluateTrial&& evaluateTrial, ReadFrame&& readFrame, std::stop_token stop,
                                         bool commitRequestedEndpoint = false)
    -> std::optional<decltype(readFrame(confirmed, requestedSeconds))> {
    if (stop.stop_requested() || requestedSeconds < checkpoint.latestRequestedSeconds) {
        return std::nullopt;
    }
    checkpoint.latestRequestedSeconds = requestedSeconds;
    while (checkpoint.ageSeconds < requestedSeconds) {
        const double unconstrainedStep =
            std::min(checkpoint.nextStepLimitSeconds, std::max(firstStepSeconds, checkpoint.ageSeconds * stepGrowth));
        // A scheduled physical event needs an accepted state on its boundary.
        const double remainingSeconds = requestedSeconds - checkpoint.ageSeconds;
        const double scheduledStep =
            commitRequestedEndpoint ? std::min(unconstrainedStep, remainingSeconds) : unconstrainedStep;
        double step = scheduledStep;
        while (true) {
            if (stop.stop_requested() || checkpoint.ageSeconds + step <= checkpoint.ageSeconds) {
                return std::nullopt;
            }
            if (evaluateTrial(confirmed, trial, step, checkpoint.ageSeconds, scheduledStep, false)) {
                break;
            }
            step *= 0.5;
        }
        if (stop.stop_requested()) {
            return std::nullopt;
        }
        const double acceptedAge =
            commitRequestedEndpoint && step == remainingSeconds ? requestedSeconds : checkpoint.ageSeconds + step;
        if (acceptedAge <= requestedSeconds) {
            std::swap(confirmed, trial);
            checkpoint.ageSeconds = acceptedAge;
            const double stepForGrowth = commitRequestedEndpoint && step == scheduledStep ? unconstrainedStep : step;
            checkpoint.nextStepLimitSeconds = stepForGrowth * (1.0 + stepGrowth);
            continue;
        }

        // The next canonical state is beyond the requested time. Use disposable
        // shorter samples, possibly with retries, solely for the readout.
        std::optional<Frame> partial;
        double sampledAge = checkpoint.ageSeconds;
        double nextSampleLimit = requestedSeconds - sampledAge;
        while (sampledAge < requestedSeconds) {
            double sampleStep = std::min(nextSampleLimit, requestedSeconds - sampledAge);
            const double lookahead = partial ? acceptedAge - sampledAge : step;
            const auto& current = partial ? *partial : confirmed;
            while (true) {
                if (stop.stop_requested() || sampledAge + sampleStep <= sampledAge) {
                    return std::nullopt;
                }
                if (evaluateTrial(current, trial, sampleStep, sampledAge, lookahead, true)) {
                    break;
                }
                sampleStep *= 0.5;
            }
            if (stop.stop_requested()) {
                return std::nullopt;
            }
            sampledAge += sampleStep;
            if (sampledAge >= requestedSeconds) {
                return readFrame(trial, requestedSeconds);
            }
            nextSampleLimit = sampleStep * (1.0 + stepGrowth);
            if (partial) {
                std::swap(*partial, trial);
            } else {
                partial = trial;
            }
        }
    }
    return readFrame(confirmed, requestedSeconds);
}

} // namespace derivean::simulation
