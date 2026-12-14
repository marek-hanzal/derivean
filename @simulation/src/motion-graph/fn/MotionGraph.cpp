#include "motion-graph/fn/MotionGraph.hpp"
#include "motion-graph/fn/MotionBoundary.hpp"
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
    const auto boundary = motionBoundary(context, retry);
    if (!boundary) {
        return reject(std::format("{} Requested {} of {} s. {}", reason, retry, seconds, boundary.error()));
    }
    return {MotionOutput{}, MotionDecision{{graph::CalculationAction::split, *boundary, reason}}};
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
    const double seconds = motionDuration(physical.durationSeconds);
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
