#pragma once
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
[[nodiscard]] std::expected<void, std::string> admitMotionCut(MotionCuts<Failure>& cuts, MotionHistory& history,
                                                              const MotionTrial& trial, const MotionLimits& limits,
                                                              std::size_t pending, auto&& describeFailure) {
    const auto remaining = remainingMotionSteps(history, limits, pending);
    if (auto allowed = checkMotionCut(trial, limits, remaining, cuts.consecutive); !allowed) {
        return allowed;
    }
    if (trial.failure->materialLimit) {
        cuts.unresolved.emplace_back(trial.physical.beginSeconds + trial.physical.durationSeconds, describeFailure());
    }
    ++cuts.consecutive;
    ++history.report.rejectedSubsteps;
    return {};
}

template <class Failure> void resolveMotionCuts(MotionCuts<Failure>& cuts, const time::ExactSeconds& endSeconds) {
    cuts.consecutive = 0;
    while (!cuts.unresolved.empty() && cuts.unresolved.back().first <= endSeconds) {
        cuts.unresolved.pop_back();
    }
}
} // namespace derivean::simulation::motion
