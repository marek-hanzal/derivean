#include "motion-graph/fn/MotionGraph.hpp"
#include "motion-graph/fn/MotionBoundary.hpp"
#include "planet-motion-stage/fn/AdvanceMotionStage.hpp"
#include "planet-motion-stage/fn/EvaluateStage.hpp"
#include "planet-motion-stage/fn/StepResolution.hpp"
#include <algorithm>
#include <cmath>
#include <format>

namespace derivean::simulation::motion {
namespace {
using Result = std::tuple<MotionOutput, MotionDecision>;

Result reject(std::string reason) {
    return {MotionOutput{}, MotionDecision{{graph::CalculationAction::reject, {}, std::move(reason)}}};
}

std::string describeError(const MotionError& error) {
    const auto location = error.point ? std::format("point {}", *error.point) : "whole body";
    return std::format("Motion at {}, +{} s. {}", location, error.elapsedSeconds, error.reason);
}

Result resolveFailure(const graph::CalculationContext& context, const MotionError& error, double seconds,
                      const std::shared_ptr<const MotionStage>& source, const MotionLimits& limits) {
    const auto reason = describeError(error);
    if (!error.retrySeconds) {
        return reject(reason);
    }
    // Admission estimate for the current state. Never extrapolate this rate into a physical successor.
    const auto [physicalLimit, point] = stableDuration(*source);
    const auto limit = std::min(physicalLimit, limits.maximumSubstepSeconds);
    if (seconds > limit * static_cast<double>(limits.maximumSubsteps)) {
        return reject(
            std::format("{}. Motion budget exceeded for {} s, {} substeps left at current limit {} s at point {}",
                        reason, seconds, limits.maximumSubsteps, limit, point));
    }
    const auto retry = *error.retrySeconds;
    const auto boundary = motionBoundary(context, retry);
    if (!boundary) {
        return reject(std::format("{}. Requested {} of {} s. {}", reason, retry, seconds, boundary.error()));
    }
    return {MotionOutput{
                std::make_shared<const MotionTrial>(source, context.physicalInterval, nullptr, error.materialLimit)},
            MotionDecision{{graph::CalculationAction::split, *boundary, reason}}};
}
} // namespace

std::tuple<MotionOutput, MotionDecision> advanceMotionInterval(const refinement::SettlementOutput& settled,
                                                               const refinement::IntervalInput& frame,
                                                               const MotionAccuracyLimits& limits,
                                                               const MotionCancellation& cancellation,
                                                               const MotionStart& start) {
    if (!settled.value) {
        return reject(settled.value.error());
    }
    if (!*settled.value || !(*settled.value)->source || !(*settled.value)->source->fields ||
        !(*settled.value)->replacements.empty()) {
        return reject("Lagrangian motion requires a settled inventory without unapplied transfers");
    }
    const auto& matter = (*settled.value)->source;
    const auto& physical = frame.value.physicalInterval;
    const double seconds = motionDuration(physical.durationSeconds);
    if (!(seconds > 0 && std::isfinite(seconds))) {
        return reject("Physical duration cannot be resolved in seconds");
    }

    auto source = start.value;
    if (source && source->matter != matter) {
        return reject("Superseded motion stage");
    }
    if (!source) {
        auto initial = evaluateStage(matter, recoverMotionMaterial, cancellation.value);
        if (!initial) {
            return reject(describeError(initial.error()));
        }
        source = std::make_shared<const MotionStage>(std::move(*initial));
    }
    // S03 owns subdivision and the successor revision. Every trial starts on the identical settled view.
    auto single = limits.value;
    single.maximumSubsteps = 1;
    auto trial = advanceMotionStage(*source, matter->fields->revision, seconds, recoverMotionMaterial,
                                    cancellation.value, single);
    if (!trial) {
        return resolveFailure(frame.value, trial.error(), seconds, source, limits.value);
    }
    auto step = std::make_shared<const MotionStepTrial>(std::move(*trial));
    return {MotionOutput{std::make_shared<const MotionTrial>(source, physical, std::move(step))}, MotionDecision{}};
}
} // namespace derivean::simulation::motion
