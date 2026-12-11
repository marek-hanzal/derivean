#pragma once

#include "planet-surface-input/fn/HandlePlanetSurfaceInput.hpp"
#include "planet-surface/schema/PlanetSurfaceSessionState.hpp"
#include "surface-motion/fn/AdvanceSurfaceMotion.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <algorithm>
#include <cstdio>

namespace derivean::application {

// Build the next desired orientation from the latest input. The explorer
// exposed to render, HUD and MCP stays at the last committed pose.
[[nodiscard]] inline engine::surfaceExplorer::SurfaceExplorer requestedSurfacePose(
    const PlanetSurfaceSessionState& session) {
    auto pose = session.explorer;
    if (!session.motion.inputs.empty()) {
        const auto& latest = session.motion.inputs.back();
        pose.yawRadians = latest.yawRadians;
        pose.pitchRadians = latest.pitchRadians;
        pose.flying = latest.flying;
    }
    return pose;
}

inline void queuePlanetSurfaceMotion(PlanetSurfaceSessionState& session, std::uint64_t timestampNanoseconds,
                                     const engine::surfaceExplorer::SurfaceExplorer& pose) {
    using namespace simulation::time;
    using namespace engine::surfaceExplorer;
    if (session.navigation.opened || !session.controls.lookCaptured) {
        session.controls.heldKeys.reset();
    }
    const auto motion = readPlanetSurfaceMotion(session.controls);
    if (!drivesSurfaceMotion(motion, pose.flying)) {
        session.controls.movementBlocksAdvance = false;
    }
    if (!session.hasLanded) {
        return;
    }
    const auto& inputs = session.motion.inputs;
    const auto& previous = inputs.empty() ? session.motion.held : inputs.back().motion;
    const auto priorPose = requestedSurfacePose(session);
    if (!motion.jump && motion.forward == previous.forward && motion.lateral == previous.lateral &&
        motion.accelerated == previous.accelerated && motion.vertical == previous.vertical &&
        motion.cruiseMetersPerSecond == previous.cruiseMetersPerSecond && pose.yawRadians == priorPose.yawRadians &&
        pose.pitchRadians == priorPose.pitchRadians && pose.flying == priorPose.flying) {
        return;
    }
    auto clock = session.timeline.targetClock;
    if (session.runningClock && timestampNanoseconds > session.liveOriginNanoseconds) {
        const double elapsedSeconds = static_cast<double>(timestampNanoseconds - session.liveOriginNanoseconds) /
                                      static_cast<double>(SDL_NS_PER_SECOND);
        const auto mapped = advanceSimulationClock(session.liveOriginClock, elapsedSeconds);
        if (compareSimulationClocks(mapped, clock) > 0) {
            clock = mapped;
        }
    }
    // SDL is an ordered stream. A late transition takes effect at the next
    // unsealed instant, never retroactively inside an admitted tick.
    if (!inputs.empty() && compareSimulationClocks(clock, inputs.back().clock) < 0) {
        clock = inputs.back().clock;
    }
    const TimedSurfaceMotion input{clock, motion, pose.yawRadians, pose.pitchRadians, pose.flying};
    if (!queueSurfaceMotion(session.motion, input)) {
        std::fprintf(stderr, "[surface] Rejected invalid timed movement input.\n");
    }
}

inline void queuePlanetSurfaceMotion(PlanetSurfaceSessionState& session, const SDL_Event& event,
                                     const engine::surfaceExplorer::SurfaceExplorer& pose) {
    queuePlanetSurfaceMotion(session, event.common.timestamp, pose);
}

} // namespace derivean::application
