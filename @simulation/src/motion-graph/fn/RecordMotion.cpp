#include "motion-graph/fn/RecordMotion.hpp"
#include "motion-balance/fn/AccumulateMotionWork.hpp"
#include "motion-graph/fn/MotionBoundary.hpp"
#include "planet-motion/fn/CheckMotionBalance.hpp"
#include <algorithm>
#include <cmath>
#include <format>

namespace derivean::simulation::motion {
std::expected<void, std::string> recordMotion(MotionHistory& history, const time::PhysicalInterval& root,
                                              const gravity::GravityMechanics& start, const MotionTrial& trial) {
    const auto& interval = trial.physical;
    if (interval.beginSeconds != root.beginSeconds + history.coveredSeconds || interval.durationSeconds <= 0 ||
        history.coveredSeconds + interval.durationSeconds > root.durationSeconds) {
        return std::unexpected("Motion trial skipped, repeated or exceeded physical time");
    }
    if (!trial.source || !trial.source->matter || !trial.source->matter->fields || !trial.step) {
        return std::unexpected("Incomplete motion trial");
    }
    const auto& accepted = *trial.step;
    const auto& acceleration = accepted.end.forces.averages;
    const auto count = trial.source->matter->fields->extents.size();
    const auto seconds = motionDuration(interval.durationSeconds);
    auto& report = history.report;
    if (accepted.work.size() != count || acceleration.size() != count || !(seconds > 0) || !std::isfinite(seconds)) {
        return std::unexpected("Missing work, acceleration or time coverage for an accepted motion trial");
    }
    if (report.substeps == 0) {
        report.work.resize(count);
        history.roundoff.resize(count);
        report.shortestSubstepSeconds = seconds;
    }
    if (report.work.size() != count || history.roundoff.size() != count) {
        return std::unexpected("Motion trial changed support before closing the work integral");
    }
    history.coveredSeconds += interval.durationSeconds;
    const bool last = history.coveredSeconds == root.durationSeconds;
    for (std::size_t point = 0; point < count; ++point) {
        if (!detail::accumulateMotionWork(report.work[point], history.roundoff[point], accepted.work[point], last)) {
            return std::unexpected(std::format("Unrepresentable motion work or impulse at point {}", point));
        }
    }
    report.shortestSubstepSeconds = std::min(report.shortestSubstepSeconds, seconds);
    report.longestSubstepSeconds = std::max(report.longestSubstepSeconds, seconds);
    report.maximumRelativeError = std::max(report.maximumRelativeError, accepted.relativeError);
    ++report.substeps;
    if (last) {
        report.elapsedSeconds = motionDuration(root.durationSeconds);
        report.acceleration = acceleration;
        const auto balance =
            checkMotionBalance(start, accepted.end.gravity.mechanics, report.elapsedSeconds, report.work);
        if (!balance) {
            const auto& error = balance.error();
            const auto location = error.point ? std::format("point {}", *error.point) : "whole body";
            return std::unexpected(std::format("Root motion balance at {} after {} s. {}", location,
                                               root.durationSeconds.str(), error.reason));
        }
        report.balance = *balance;
    }
    return {};
}
} // namespace derivean::simulation::motion
