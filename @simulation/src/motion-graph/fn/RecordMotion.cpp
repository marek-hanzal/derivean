#include "motion-graph/fn/RecordMotion.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "motion-graph/fn/MotionBoundary.hpp"
#include "planet-motion/fn/CheckMotionBalance.hpp"
#include <algorithm>
#include <cmath>
#include <format>

namespace derivean::simulation::motion {
namespace {
void add(double& sum, double& remainder, double term, bool last) {
    world::CompensatedSum accumulated{sum, remainder};
    world::accumulate(accumulated, term);
    sum = last ? world::combined(accumulated) : accumulated.sum;
    remainder = accumulated.remainder;
}

void add(world::Vector3Double& sum, world::Vector3Double& remainder, world::Vector3Double term, bool last) {
    add(sum.coordinateX, remainder.coordinateX, term.coordinateX, last);
    add(sum.coordinateY, remainder.coordinateY, term.coordinateY, last);
    add(sum.coordinateZ, remainder.coordinateZ, term.coordinateZ, last);
}

void addWork(MotionWork& sum, MotionWork& remainder, const MotionWork& work, bool last) {
    add(sum.pressureWorkJoules, remainder.pressureWorkJoules, work.pressureWorkJoules, last);
    add(sum.gravityWorkJoules, remainder.gravityWorkJoules, work.gravityWorkJoules, last);
    add(sum.pressureImpulseKilogramMetersPerSecond, remainder.pressureImpulseKilogramMetersPerSecond,
        work.pressureImpulseKilogramMetersPerSecond, last);
    add(sum.gravityImpulseKilogramMetersPerSecond, remainder.gravityImpulseKilogramMetersPerSecond,
        work.gravityImpulseKilogramMetersPerSecond, last);
}
} // namespace

std::expected<void, std::string> recordMotion(MotionHistory& history, const time::PhysicalInterval& root,
                                              const gravity::GravityMechanics& start, const MotionTrial& trial) {
    const auto& interval = trial.physical;
    if (interval.beginSeconds != root.beginSeconds + history.coveredSeconds || interval.durationSeconds <= 0 ||
        history.coveredSeconds + interval.durationSeconds > root.durationSeconds) {
        return std::unexpected("Motion trial skipped, repeated or exceeded physical time");
    }
    const auto& accepted = trial.result.report;
    const auto count = trial.source->fields->extents.size();
    auto& report = history.report;
    if (accepted.work.size() != count || accepted.acceleration.size() != count || accepted.substeps != 1 ||
        accepted.elapsedSeconds != motionDuration(interval.durationSeconds)) {
        return std::unexpected("Missing work, acceleration or time coverage for an accepted motion trial");
    }
    if (report.substeps == 0) {
        report.work.resize(count);
        history.roundoff.resize(count);
        report.shortestSubstepSeconds = accepted.elapsedSeconds;
    }
    if (report.work.size() != count) {
        return std::unexpected("Motion trial changed support before closing the work integral");
    }
    history.coveredSeconds += interval.durationSeconds;
    const bool last = history.coveredSeconds == root.durationSeconds;
    for (std::size_t point = 0; point < count; ++point) {
        addWork(report.work[point], history.roundoff[point], accepted.work[point], last);
    }
    report.shortestSubstepSeconds = std::min(report.shortestSubstepSeconds, accepted.elapsedSeconds);
    report.longestSubstepSeconds = std::max(report.longestSubstepSeconds, accepted.elapsedSeconds);
    report.maximumRelativeError = std::max(report.maximumRelativeError, accepted.maximumRelativeError);
    ++report.substeps;
    report.rejectedSubsteps += accepted.rejectedSubsteps;
    if (last) {
        report.elapsedSeconds = motionDuration(root.durationSeconds);
        report.acceleration = accepted.acceleration;
        const auto balance = checkMotionBalance(start, trial.result.mechanics, report.elapsedSeconds, report.work);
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
