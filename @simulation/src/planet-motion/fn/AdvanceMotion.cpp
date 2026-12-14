#include "planet-motion/fn/AdvanceMotion.hpp"
#include "planet-motion-stage/fn/AdvanceMotionStage.hpp"
#include "planet-motion-stage/fn/EvaluateStage.hpp"
#include "planet-motion-stage/fn/StepResolution.hpp"
#include "planet-motion/fn/CheckMotionBalance.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <stdexcept>

namespace derivean::simulation::motion {
namespace {
MotionResult finish(MotionStage&& stage, MotionReport&& report) {
    report.acceleration = std::move(stage.forces.averages);
    return {std::move(stage.matter), std::move(stage.material.states), std::move(stage.gravity.mechanics),
            std::move(report)};
}

void includeTrial(MotionReport& report, const MotionStepTrial& trial, double seconds) {
    for (std::size_t point = 0; point < report.work.size(); ++point) {
        auto& accumulated = report.work[point];
        const auto& addition = trial.work[point];
        accumulated.pressureWorkJoules += addition.pressureWorkJoules;
        accumulated.gravityWorkJoules += addition.gravityWorkJoules;
        accumulated.pressureImpulseKilogramMetersPerSecond = addVectors(
            accumulated.pressureImpulseKilogramMetersPerSecond, addition.pressureImpulseKilogramMetersPerSecond);
        accumulated.gravityImpulseKilogramMetersPerSecond = addVectors(
            accumulated.gravityImpulseKilogramMetersPerSecond, addition.gravityImpulseKilogramMetersPerSecond);
    }
    report.shortestSubstepSeconds = report.substeps ? std::min(report.shortestSubstepSeconds, seconds) : seconds;
    report.longestSubstepSeconds = std::max(report.longestSubstepSeconds, seconds);
    report.maximumRelativeError = std::max(report.maximumRelativeError, trial.relativeError);
    report.balance = trial.balance;
    ++report.substeps;
}

std::expected<double, MotionError> chooseDuration(const MotionStage& stage, double remaining, MotionLimits limits,
                                                  const MotionReport& report) {
    const auto [physicalLimit, point] = stableDuration(stage);
    const double limit = std::min(physicalLimit, limits.maximumSubstepSeconds);
    if (!(limit > 0) || report.substeps >= limits.maximumSubsteps) {
        return std::unexpected(MotionError{"motion exhausted the substep budget", point, report.elapsedSeconds});
    }
    if (remaining <= limit) {
        return remaining;
    }
    // Leave room for the sound speed and element altitude to change during a trial.
    const double retry = std::min(0.95 * physicalLimit, limits.maximumSubstepSeconds);
    const double parts = std::ceil(remaining / retry);
    if (parts > static_cast<double>(limits.maximumSubsteps - report.substeps)) {
        return std::unexpected(
            MotionError{"motion requires shorter physical intervals", point, report.elapsedSeconds, retry});
    }
    return remaining / parts;
}
} // namespace

std::expected<MotionResult, MotionError> advanceMotion(const world::MatterView& start, std::uint64_t revision,
                                                       double durationSeconds, MaterialProvider material,
                                                       std::stop_token cancellation, MotionLimits limits) try {
    if (!start || !start->fields || start->fields->extents.empty() || !material || !std::isfinite(durationSeconds) ||
        durationSeconds < 0 || !(limits.maximumSubstepSeconds > 0) || !std::isfinite(limits.maximumRelativeError) ||
        !(limits.maximumRelativeError > 0) || !limits.maximumSubsteps) {
        return std::unexpected(MotionError{"invalid motion inventory, duration, material provider or limits"});
    }
    auto stage = evaluateStage(start, material, cancellation);
    if (!stage) {
        return std::unexpected(stage.error());
    }
    MotionReport report;
    if (durationSeconds == 0) {
        return finish(std::move(*stage), std::move(report));
    }
    const auto initial = stage->gravity.mechanics;
    report.work.resize(start->fields->extents.size());
    std::optional<MotionError> materialLimit;
    while (report.elapsedSeconds < durationSeconds) {
        const double remaining = durationSeconds - report.elapsedSeconds;
        auto seconds = chooseDuration(*stage, remaining, limits, report);
        if (!seconds) {
            return std::unexpected(seconds.error());
        }
        for (unsigned attempt = 0;; ++attempt) {
            const double next = *seconds == remaining ? durationSeconds : report.elapsedSeconds + *seconds;
            if (!(next > report.elapsedSeconds) || !(*seconds * 0.5 > 0)) {
                return std::unexpected(
                    materialLimit.value_or(MotionError{"unrepresentable motion interval", {}, report.elapsedSeconds}));
            }
            if (cancellation.stop_requested()) {
                return std::unexpected(MotionError{"motion cancelled", {}, report.elapsedSeconds});
            }
            auto trial = advanceMotionStage(*stage, revision, *seconds, material, cancellation, limits);
            if (trial) {
                includeTrial(report, *trial, *seconds);
                report.elapsedSeconds = next;
                stage = std::move(trial->end);
                if (materialLimit && next >= materialLimit->elapsedSeconds) {
                    materialLimit.reset();
                }
                break;
            }
            ++report.rejectedSubsteps;
            auto failure = std::move(trial.error());
            failure.elapsedSeconds += report.elapsedSeconds;
            if (failure.materialLimit) {
                materialLimit = failure;
                materialLimit->retrySeconds.reset();
            }
            if (attempt >= 24 && materialLimit && !cancellation.stop_requested()) {
                return std::unexpected(std::move(*materialLimit));
            }
            if (cancellation.stop_requested() || attempt >= 24) {
                failure.retrySeconds.reset();
            }
            if (!failure.retrySeconds || limits.maximumSubsteps == 1) {
                return std::unexpected(std::move(failure));
            }
            seconds = *failure.retrySeconds;
        }
    }
    if (report.substeps > 1) {
        auto balance = checkMotionBalance(initial, stage->gravity.mechanics, durationSeconds, report.work);
        if (!balance) {
            auto error = std::move(balance.error());
            error.elapsedSeconds = report.elapsedSeconds;
            return std::unexpected(std::move(error));
        }
        report.balance = *balance;
    }
    return finish(std::move(*stage), std::move(report));
} catch (const std::bad_alloc&) {
    return std::unexpected(MotionError{"motion exhausted storage"});
} catch (const std::length_error&) {
    return std::unexpected(MotionError{"motion storage capacity exceeded"});
}
} // namespace derivean::simulation::motion
