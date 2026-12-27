#pragma once

#include "planet/schema/PlanetSurfaceFrame.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"
#include "surface-session/schema/SurfaceTimeTransitionState.hpp"

#include <chrono>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <string>

namespace derivean::application {

struct PlanetSurfaceSessionState {
    PlanetSurfaceFrame surface{};
    std::unique_ptr<engine::surfaceExplorer::SurfacePlayerCollision> surfaceCollision;
    std::uint64_t surfaceRevision = 0U;
    std::uint64_t surfaceLandingGeneration = 0U;
    std::size_t lastVisibleChunkCount = 0U;
    std::uint32_t lastHeightfieldChunkCount = 0U;
    double lastSurfaceCollisionMilliseconds = 0.0;
    bool motionSteppedSinceLiveStep = false;
    double lastHorizontalSpeedMetersPerSecond = 0.0;
    std::chrono::steady_clock::time_point lastHorizontalMotionTimestamp{};
    bool hasHorizontalMotionTimestamp = false;
    engine::surfaceSession::SurfaceTimeTransitionRequest pendingTimeTransition{};
    std::optional<std::string> pendingTimeTransitionError{};
};

} // namespace derivean::application
