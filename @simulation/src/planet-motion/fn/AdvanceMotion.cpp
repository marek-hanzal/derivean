#include "planet-motion/fn/AdvanceMotion.hpp"
#include "interval-execution/fn/SplitInterval.hpp"
#include "material-geometry/fn/ScaledInteger.hpp"
#include "motion-graph/fn/AdmitMotionCut.hpp"
#include "motion-graph/fn/MotionBoundary.hpp"
#include "motion-graph/fn/MotionGraph.hpp"
#include "motion-graph/fn/RecordMotion.hpp"
#include "planet-motion-stage/fn/EvaluateStage.hpp"
#include "planet-motion/fn/EvaluateMotion.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include <cmath>
#include <format>
#include <stdexcept>

namespace derivean::simulation::motion {
namespace {
std::unexpected<MotionError> withEarlierTrial(MotionError failure, const MotionCuts<MotionError>& cuts) {
    if (!cuts.unresolved.empty() && !failure.materialLimit) {
        const auto& earlier = cuts.unresolved.back().second;
        const auto where = earlier.point ? std::format("point {}", *earlier.point) : "whole body";
        failure.reason += std::format(". Earlier unresolved S04 trial at {}, +{} s. {}", where, earlier.elapsedSeconds,
                                      earlier.reason);
    }
    return std::unexpected(std::move(failure));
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
    if (durationSeconds == 0) {
        return evaluateMotion(start, material, cancellation);
    }
    auto initial = evaluateStage(start, material, cancellation);
    if (!initial) {
        return std::unexpected(std::move(initial.error()));
    }
    const auto opening = initial->gravity.mechanics;
    auto stage = std::make_shared<const MotionStage>(std::move(*initial));
    // A single settled region. The caller supplies its material law and revision. No lease or publication.
    const time::PhysicalInterval root{0, time::ExactSeconds{world::rationalCoordinate(durationSeconds)}};
    auto current = interval::rootInterval(start->fields->revision);
    interval::Interval remainder;
    MotionHistory history;
    MotionCuts<MotionError> cuts;
    while (current) {
        const std::size_t pending = remainder ? 1 : 0;
        const auto physical = time::physicalInterval(root, current);
        if (!physical || !remainingMotionSteps(history, limits, pending)) {
            return withEarlierTrial(
                {"Missing physical interval or motion budget", {}, motionDuration(history.coveredSeconds)}, cuts);
        }
        const graph::CalculationContext context{0, current, *physical, limits.maximumRelativeError};
        const auto [output, decision] = proposeMotion(context, stage, revision, material, cancellation, limits);
        if (!output.value) {
            return withEarlierTrial({decision.value.reason, {}, motionDuration(physical->beginSeconds)}, cuts);
        }
        const auto& trial = *output.value;
        if (trial.failure) {
            auto error = *trial.failure;
            error.elapsedSeconds = motionDuration(physical->beginSeconds +
                                                  time::ExactSeconds{world::rationalCoordinate(error.elapsedSeconds)});
            if (decision.value.action != graph::CalculationAction::split || !decision.value.position) {
                if (error.coordinateLimit || error.retrySeconds) {
                    error.retrySeconds.reset();
                    return withEarlierTrial(std::move(error), cuts);
                }
                return std::unexpected(std::move(error));
            }
            auto admitted = admitMotionCut(cuts, history, trial, limits, current, pending, [&] {
                return error;
            });
            if (!admitted) {
                // Single-trial callers inspect the original law diagnostic and any physical retry offset.
                if (limits.maximumSubsteps > 1) {
                    error.reason += ". " + admitted.error();
                }
                return withEarlierTrial(std::move(error), cuts);
            }
            // The isolated call has no other producer of interval boundaries.
            auto children = interval::splitInterval(current, *decision.value.position, remainder);
            if (!children) {
                return withEarlierTrial({children.error(), error.point, motionDuration(physical->beginSeconds)}, cuts);
            }
            current = std::move(children->first);
            remainder = std::move(children->second);
            continue;
        }
        if (auto added = recordMotion(history, root, opening, trial); !added) {
            return withEarlierTrial(
                {std::move(added.error()), {}, motionDuration(physical->beginSeconds + physical->durationSeconds)},
                cuts);
        }
        resolveMotionCuts(cuts, history.coveredSeconds);
        stage = {trial.step, &trial.step->end};
        current = std::move(remainder);
    }
    if (history.coveredSeconds != root.durationSeconds) {
        return std::unexpected(MotionError{"Motion did not cover the complete physical sample"});
    }
    return MotionResult{stage->matter, stage->material.states, stage->gravity.mechanics, std::move(history.report)};
} catch (const std::bad_alloc&) {
    return std::unexpected(MotionError{"motion exhausted storage"});
} catch (const std::length_error&) {
    return std::unexpected(MotionError{"motion storage capacity exceeded"});
}
} // namespace derivean::simulation::motion
