#include "player/fn/ComputePlayerMapPose.hpp"

#include "math/fn/Vector3DoubleOperations.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <cmath>

namespace derivean::engine::player {

PlayerMapPose computePlayerMapPose(const world::SimulationWorldState& worldState) noexcept {
    if (worldState.pendingSurfaceTransition.departingPlayerMapPose) {
        return *worldState.pendingSurfaceTransition.departingPlayerMapPose;
    }

    using namespace simulation::math;
    const auto& anchor = worldState.surfaceAnchor;
    const auto& camera = worldState.cameraState;
    const auto positionDirection = voxel::convertLocalOffsetToPlanetDirection(
        anchor, camera.surfacePositionMeters.x, -camera.surfacePositionMeters.z
    );
    const double yawRadians = camera.surfaceYawRadians;
    const auto horizontalHeading = addVectors(
        scaleVector(anchor.eastAxis, std::sin(yawRadians)),
        scaleVector(anchor.northAxis, std::cos(yawRadians))
    );
    // Put the surface yaw in the tangent plane at the player, as a reanchor does for surface controls.
    const auto tangentHeading = subtractVectors(
        horizontalHeading, scaleVector(positionDirection, computeDotProduct(horizontalHeading, positionDirection))
    );
    return {positionDirection, normalizeVector(tangentHeading)};
}

} // namespace derivean::engine::player
