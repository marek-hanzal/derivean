#include "motion-graph/fn/AdmitMotionCut.hpp"
#include "motion-graph/fn/MotionBoundary.hpp"
#include "planet-motion-stage/fn/StepResolution.hpp"
#include <algorithm>
#include <format>

namespace derivean::simulation::motion {
std::size_t remainingMotionSteps(const MotionHistory& history, const MotionLimits& limits, std::size_t pending) {
    if (history.report.substeps >= limits.maximumSubsteps) {
        return 0;
    }
    const auto remaining = limits.maximumSubsteps - history.report.substeps;
    return pending < remaining ? remaining - pending : 0;
}

std::expected<void, std::string> checkMotionCut(const MotionTrial& trial, const MotionLimits& limits,
                                                std::size_t remaining, std::size_t consecutive) {
    if (!trial.source || trial.step || !trial.failure || !trial.failure->retrySeconds) {
        return std::unexpected("Missing motion cut proposal");
    }
    // Estimate capacity on the same immutable stage. An impact offset or a safety margin
    // shortens this proposal alone and must never act as a ceiling on all its siblings.
    const auto [physicalLimit, point] = stableDuration(*trial.source);
    const auto limit = std::min(physicalLimit, limits.maximumSubstepSeconds);
    const auto seconds = motionDuration(trial.physical.durationSeconds);
    if (seconds > limit * static_cast<double>(remaining)) {
        return std::unexpected(
            std::format("Motion budget exceeded for {} s, {} substeps left at current limit {} s at point {}", seconds,
                        remaining, limit, point));
    }
    if (remaining < 2 || consecutive >= 24) {
        return std::unexpected("Motion subdivision budget exhausted");
    }
    return {};
}
} // namespace derivean::simulation::motion
