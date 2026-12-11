#include "surface-motion/fn/AdvanceSurfaceMotion.hpp"

#include "surface-flight-speed/fn/SurfaceFlightSpeed.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::surfaceExplorer {

namespace {

using namespace simulation::time;

// Binary-exact cadence. At sprint speed travel stays below half a 1/8 m
// column. High-speed flight still subdivides by the collision travel limit.
constexpr double movementIntervalSeconds = 1.0 / 128.0;

bool atRest(const SurfaceExplorer& explorer, const SurfaceMotion& held) noexcept {
    return !drivesSurfaceMotion(held, explorer.flying) && !held.jump &&
           (explorer.flying || (explorer.altitudeMeters == 0.0 && explorer.radialVelocityMetersPerSecond == 0.0));
}

} // namespace

double drivenSurfaceMotionSeconds(const SurfaceMotionTimeline& timeline, bool flying, SimulationClock target) noexcept {
    auto cursor = timeline.confirmed;
    bool driven = drivesSurfaceMotion(timeline.held, flying);
    double seconds = 0.0;
    for (const auto& input : timeline.inputs) {
        if (compareSimulationClocks(input.clock, target) >= 0) {
            break;
        }
        if (driven) {
            seconds += computeSimulationClockDifferenceSeconds(input.clock, cursor);
        }
        cursor = input.clock;
        driven = drivesSurfaceMotion(input.motion, input.flying);
    }
    return seconds + (driven ? computeSimulationClockDifferenceSeconds(target, cursor) : 0.0);
}

bool queueSurfaceMotion(SurfaceMotionTimeline& timeline, const TimedSurfaceMotion& input) {
    const auto& motion = input.motion;
    if (!isFiniteSimulationClock(input.clock) || compareSimulationClocks(input.clock, timeline.confirmed) < 0 ||
        !std::isfinite(input.yawRadians) || !std::isfinite(input.pitchRadians) ||
        !(std::abs(motion.forward) <= 1.0 && std::abs(motion.lateral) <= 1.0 && std::abs(motion.vertical) <= 1.0 &&
          motion.cruiseMetersPerSecond >= minimumFlightMetersPerSecond &&
          motion.cruiseMetersPerSecond <= maximumFlightMetersPerSecond)) {
        return false;
    }
    const auto position = std::upper_bound(timeline.inputs.begin(), timeline.inputs.end(), input.clock,
                                           [](const SimulationClock& clock, const TimedSurfaceMotion& queued) {
                                               return compareSimulationClocks(clock, queued.clock) < 0;
                                           });
    timeline.inputs.insert(position, input);
    return true;
}

SimulationProgress wakeSurfaceMotion(SurfaceMotionTimeline& timeline, SurfaceExplorer& explorer,
                                     SurfacePlayerCollision& collision, SimulationAdvance request, double radiusMeters,
                                     double gravityMetersPerSecondSquared, double maximumAltitudeMeters,
                                     const SurfaceRelief* relief, MotionBoundary boundary) {
    if (!isFiniteSimulationClock(request.target) || !isFiniteSimulationClock(timeline.confirmed) ||
        compareSimulationClocks(request.target, timeline.confirmed) < 0) {
        return SimulationProgress::Rejected;
    }
    while (true) {
        auto candidate = explorer;
        auto held = timeline.held;
        std::size_t consumed = 0;
        for (const auto& input : timeline.inputs) {
            if (!areSimulationClocksEqual(input.clock, timeline.confirmed)) {
                break;
            }
            if (candidate.flying != input.flying) {
                toggleSurfaceFlight(candidate);
                held.jump = false;
            }
            candidate.yawRadians = input.yawRadians;
            candidate.pitchRadians = input.pitchRadians;
            const bool jump = held.jump || input.motion.jump;
            held = input.motion;
            held.jump = jump && !candidate.flying;
            ++consumed;
        }

        // A timed input splits an interval without shifting the collision
        // grid. Reduce the two clock terms separately even at deep epochs.
        const bool stationary = atRest(candidate, held);
        const auto instant = normalizeSimulationClock(timeline.confirmed);
        const double offsetSeconds = std::fmod(
            std::fmod(instant.epochSeconds, movementIntervalSeconds) + instant.localSeconds, movementIntervalSeconds);
        const double untilBoundarySeconds =
            offsetSeconds < 0.0 ? -offsetSeconds : movementIntervalSeconds - offsetSeconds;
        auto end = stationary ? request.target : advanceSimulationClock(timeline.confirmed, untilBoundarySeconds);
        if (boundary == MotionBoundary::TickEndpoint && compareSimulationClocks(end, request.target) > 0) {
            end = request.target;
        }
        if (consumed < timeline.inputs.size() && compareSimulationClocks(timeline.inputs[consumed].clock, end) < 0) {
            end = timeline.inputs[consumed].clock;
        }
        const bool due =
            compareSimulationClocks(end, request.target) <= 0 && compareSimulationClocks(end, timeline.confirmed) > 0;
        const bool remainingWork = compareSimulationClocks(request.target, timeline.confirmed) > 0;
        if (!due && consumed == 0 && (!remainingWork || compareSimulationClocks(end, request.target) > 0)) {
            return SimulationProgress::CaughtUp;
        }
        if (request.stepBudget == 0) {
            return SimulationProgress::Pending;
        }
        if ((remainingWork && compareSimulationClocks(end, timeline.confirmed) <= 0) || !std::isfinite(radiusMeters) ||
            radiusMeters <= 0.0 || !std::isfinite(gravityMetersPerSecondSquared) ||
            gravityMetersPerSecondSquared < 0.0 || !std::isfinite(maximumAltitudeMeters) ||
            maximumAltitudeMeters < 0.0) {
            return SimulationProgress::Rejected;
        }
        if (due && !stationary) {
            const double seconds = computeSimulationClockDifferenceSeconds(end, timeline.confirmed);
            advanceSurfaceExplorer(collision, candidate, held, radiusMeters, gravityMetersPerSecondSquared,
                                   maximumAltitudeMeters, seconds, relief);
            if (!std::isfinite(candidate.altitudeMeters) || !std::isfinite(candidate.radialVelocityMetersPerSecond) ||
                !std::isfinite(candidate.chartMeters.x) || !std::isfinite(candidate.chartMeters.y)) {
                collision.invalidateTerrain();
                return SimulationProgress::Rejected;
            }
            // The foot can rest on a neighboring column while the center
            // column is lower. A full, unchanged gravity solve on fixed terrain
            // proves support until the next input, even at positive altitude.
            if (boundary == MotionBoundary::TickEndpoint && seconds == movementIntervalSeconds && !candidate.flying &&
                !held.jump && !drivesSurfaceMotion(held, false) && gravityMetersPerSecondSquared > 0.0 &&
                explorer.radialVelocityMetersPerSecond == 0.0 && candidate.radialVelocityMetersPerSecond == 0.0 &&
                candidate.chartMeters == explorer.chartMeters && candidate.altitudeMeters == explorer.altitudeMeters) {
                end = request.target;
                if (consumed < timeline.inputs.size() &&
                    compareSimulationClocks(timeline.inputs[consumed].clock, end) < 0) {
                    end = timeline.inputs[consumed].clock;
                }
            }
            held.jump = false;
        }
        explorer = candidate;
        timeline.held = held;
        for (std::size_t index = 0; index < consumed; ++index) {
            timeline.inputs.pop_front();
        }
        if (!due) {
            return SimulationProgress::CaughtUp;
        }
        timeline.confirmed = end;
        --request.stepBudget;
    }
}

} // namespace derivean::engine::surfaceExplorer
