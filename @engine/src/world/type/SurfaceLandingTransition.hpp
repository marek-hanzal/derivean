#pragma once

#include "player/type/PlayerMapPose.hpp"
#include "voxel/type/SurfaceAnchor.hpp"

#include <optional>

namespace derivean::engine::world {

struct SurfaceLandingTransition {
    bool pendingRegionSwitch = false;
    bool isNearbyFootprintShift = false;
    double nearbyDeltaEastMeters = 0.0;
    double nearbyDeltaNorthMeters = 0.0;
    bool isReplayInProgress = false;
    double replayProgressFraction = 1.0;
    std::optional<player::PlayerMapPose> departingPlayerMapPose;
    voxel::SurfaceAnchor previousAnchor{};
    voxel::SurfaceAnchor targetAnchor{};
};

} // namespace derivean::engine::world
