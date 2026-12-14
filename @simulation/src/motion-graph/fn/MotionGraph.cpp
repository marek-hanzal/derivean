#include "motion-graph/fn/MotionGraph.hpp"
#include "interval/fn/Intervals.hpp"
#include "planet-motion/fn/AdvanceMotion.hpp"
#include <cmath>
#include <format>

namespace derivean::simulation::motion {
namespace {
using Result = std::tuple<MotionOutput, MotionDecision>;

Result reject(std::string reason) {
    return {MotionOutput{}, MotionDecision{{graph::CalculationAction::reject, {}, std::move(reason)}}};
}

Result resolveFailure(const graph::CalculationContext& context, const MotionError& error, double seconds) {
    const auto location = error.point ? std::format("point {}", *error.point) : "whole body";
    const auto reason = std::format("Motion at {}, +{} s. {}", location, error.elapsedSeconds, error.reason);
    if (!error.retrySeconds) {
        return reject(reason);
    }
    const auto retry = *error.retrySeconds;
    if (!(retry > 0 && retry < seconds)) {
        return reject(std::format("{} Invalid retry duration {} s for {} s", reason, retry, seconds));
    }

    // Exact bisection keeps both children representable and preserves a balanced pending stack.
    // Every child asks the law again from its own start. A suggested duration never advances the clock.
    const auto middle = interval::bindPosition(context.interval, {1, 2});
    if (!middle) {
        return reject(reason + " No representable midpoint for the coupled interval");
    }
    return {MotionOutput{}, MotionDecision{{graph::CalculationAction::split, *middle, reason}}};
}
} // namespace

std::tuple<MotionOutput, MotionDecision> advanceMotionInterval(const refinement::SettlementOutput& settled,
                                                               const refinement::IntervalInput& frame,
                                                               const MotionAccuracyLimits& limits,
                                                               const MotionCancellation& cancellation) {
    if (!settled.value) {
        return reject(settled.value.error());
    }
    if (!*settled.value || !(*settled.value)->source || !(*settled.value)->source->fields ||
        !(*settled.value)->replacements.empty()) {
        return reject("Lagrangian motion requires a settled inventory without unapplied transfers");
    }
    const auto& source = (*settled.value)->source;
    const auto& physical = frame.value.physicalInterval;
    const double seconds = physical.durationSeconds.convert_to<double>();
    if (!(seconds > 0 && std::isfinite(seconds))) {
        return reject("Physical duration cannot be resolved in seconds");
    }

    // S03 owns subdivision and the successor revision. A failed trial must return to the same start.
    auto single = limits.value;
    single.maximumSubsteps = 1;
    auto trial =
        advanceMotion(source, source->fields->revision, seconds, recoverMotionMaterial, cancellation.value, single);
    if (!trial) {
        return resolveFailure(frame.value, trial.error(), seconds);
    }
    if (trial->report.substeps != 1 || trial->report.elapsedSeconds != seconds) {
        return reject(std::format("Motion covered {} of {} s in {} substeps", trial->report.elapsedSeconds, seconds,
                                  trial->report.substeps));
    }
    return {MotionOutput{std::make_shared<const MotionTrial>(source, physical, std::move(*trial))}, MotionDecision{}};
}
} // namespace derivean::simulation::motion
