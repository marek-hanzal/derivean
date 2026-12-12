#pragma once

#include "planet-surface-input/fn/HandlePlanetSurfaceInput.hpp"
#include "planet-surface-input/fn/PlayerClock.hpp"
#include "surface-motion/fn/AdvanceSurfaceMotion.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <cstdio>
#include <limits>

namespace derivean::application {

// A turn is visible immediately. Translation and flight physics still use
// the ordered commands at their original timestamps.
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

[[nodiscard]] inline engine::surfaceExplorer::SurfaceExplorer surfaceCameraPose(
    const PlanetSurfaceSessionState& session) {
    auto camera = requestedSurfacePose(session);
    camera.flying = session.explorer.flying;
    return camera;
}

inline void queuePlanetSurfaceMotion(PlanetSurfaceSessionState& session, std::uint64_t timestampNanoseconds,
                                     const engine::surfaceExplorer::SurfaceExplorer& pose) {
    using namespace simulation::time;
    using namespace engine::surfaceExplorer;
    if (session.navigation.opened || !session.controls.lookCaptured) {
        session.controls.heldKeys.reset();
    }
    const auto motion = readPlanetSurfaceMotion(session.controls);
    if (!session.hasLanded || !session.playerStartNanoseconds) {
        session.controls.lastSpaceAtNanoseconds = std::numeric_limits<std::uint64_t>::max();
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
    auto clock = playerTimeAt(session, timestampNanoseconds);
    if (compareSimulationClocks(clock, session.motion.confirmed) < 0) {
        clock = session.motion.confirmed;
    }
    // SDL is an ordered stream. A late transition follows earlier commands.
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
