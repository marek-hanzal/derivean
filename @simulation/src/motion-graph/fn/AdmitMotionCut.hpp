#pragma once
#include "interval/fn/Intervals.hpp"
#include "motion-graph/schema/MotionCuts.hpp"
#include "motion-graph/schema/MotionHistory.hpp"
#include "motion-graph/schema/MotionTrial.hpp"
#include "planet-motion/schema/MotionLimits.hpp"
#include <expected>
#include <string>

namespace derivean::simulation::motion {
[[nodiscard]] std::size_t remainingMotionSteps(const MotionHistory& history, const MotionLimits& limits,
                                               std::size_t pending);
[[nodiscard]] std::expected<void, std::string> checkMotionCut(const MotionTrial& trial, const MotionLimits& limits,
                                                              std::size_t remaining, std::size_t consecutive);

template <class Failure>
[[nodiscard]] bool replacesMotionCut(const MotionCuts<Failure>& cuts, const interval::Interval& current) {
    if (!cuts.provisionalParent) {
        return false;
    }
    const auto frame = interval::intervalBounds(current);
    return frame && frame->parent == cuts.provisionalParent && frame->begin == interval::LocalCoordinate{0, 1};
}

template <class Failure>
[[nodiscard]] std::expected<void, std::string> admitMotionCut(MotionCuts<Failure>& cuts, MotionHistory& history,
                                                              const MotionTrial& trial, const MotionLimits& limits,
                                                              const interval::Interval& current, std::size_t pending,
                                                              auto&& describeFailure) {
    const bool replacing = replacesMotionCut(cuts, current);
    if (replacing && !pending) {
        return std::unexpected("Missing pending motion interval");
    }
    const auto remaining = remainingMotionSteps(history, limits, pending - replacing);
    if (auto allowed = checkMotionCut(trial, limits, remaining, cuts.consecutive); !allowed) {
        return allowed;
    }
    if (!replacing) {
        cuts.provisionalParent = current;
    }
    if (trial.failure->materialLimit) {
        cuts.unresolved.emplace_back(trial.physical.beginSeconds + trial.physical.durationSeconds, describeFailure());
    }
    ++cuts.consecutive;
    ++history.report.rejectedSubsteps;
    return {};
}

template <class Failure> void resolveMotionCuts(MotionCuts<Failure>& cuts, const time::ExactSeconds& endSeconds) {
    cuts.provisionalParent.reset();
    cuts.consecutive = 0;
    while (!cuts.unresolved.empty() && cuts.unresolved.back().first <= endSeconds) {
        cuts.unresolved.pop_back();
    }
}
} // namespace derivean::simulation::motion
