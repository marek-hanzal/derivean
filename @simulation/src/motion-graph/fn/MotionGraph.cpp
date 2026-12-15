#include "motion-graph/fn/MotionGraph.hpp"
#include "motion-graph/fn/MotionBoundary.hpp"
#include "planet-motion-stage/fn/AdvanceMotionStage.hpp"
#include "planet-motion-stage/fn/EvaluateStage.hpp"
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

MotionDecision requestCut(const graph::CalculationContext& context, MotionError& error) {
    if (error.retrySeconds && !error.coordinateLimit) {
        const auto boundary = motionBoundary(context, *error.retrySeconds);
        if (boundary) {
            return {{graph::CalculationAction::split, *boundary, describeError(error)}};
        }
        error.reason += std::format(". Requested {} of {} s. {}", *error.retrySeconds,
                                    motionDuration(context.physicalInterval.durationSeconds), boundary.error());
        error.coordinateLimit = true;
    }
    error.retrySeconds.reset();
    return {{graph::CalculationAction::reject, {}, describeError(error)}};
}
} // namespace

std::tuple<MotionOutput, MotionDecision> proposeMotion(const graph::CalculationContext& context,
                                                       const std::shared_ptr<const MotionStage>& source,
                                                       std::uint64_t revision, MaterialProvider material,
                                                       std::stop_token cancellation, MotionLimits limits) {
    const auto& physical = context.physicalInterval;
    const auto seconds = motionDuration(physical.durationSeconds);
    if (!source || !(seconds * 0.5 > 0) || !std::isfinite(seconds)) {
        return reject("Missing motion stage or unrepresentable physical duration");
    }
    limits.maximumSubsteps = 1;
    auto trial = advanceMotionStage(*source, revision, seconds, material, cancellation, limits);
    if (!trial) {
        auto error = std::move(trial.error());
        auto decision = requestCut(context, error);
        return {MotionOutput{std::make_shared<const MotionTrial>(source, physical, nullptr, std::move(error))},
                std::move(decision)};
    }
    auto step = std::make_shared<const MotionStepTrial>(std::move(*trial));
    return {MotionOutput{std::make_shared<const MotionTrial>(source, physical, std::move(step))}, MotionDecision{}};
}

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
    return proposeMotion(frame.value, source, matter->fields->revision, recoverMotionMaterial, cancellation.value,
                         limits.value);
}
} // namespace derivean::simulation::motion
