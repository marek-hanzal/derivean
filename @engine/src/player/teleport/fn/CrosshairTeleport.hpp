#pragma once

#include "camera/type/CameraRay.hpp"
#include "world/type/SimulationWorldState.hpp"

namespace derivean::engine::player {

// Instant Shift+Left-Click teleport onto the currently aimed surface crosshair target (#110).
// If the latest GPU probe does not strictly match the click ray, records the exact click ray as pending.
bool teleportPlayerToCrosshairTarget(world::SimulationWorldState& worldState);

// Completes a pending Shift+Left-Click teleport once its exact click-ray GPU probe readback arrives (#110).
bool completePendingCrosshairTeleport(world::SimulationWorldState& worldState);

// Resolves the authoritative GPU probe ray to dispatch this frame: prioritizes a pending Shift+Click ray
// (when on the same anchor generation) so turning the camera before dispatch never orphans the click (#110).
camera::CameraRay resolveSurfaceProbeRayForFrame(
    const world::SimulationWorldState& worldState,
    float viewportAspectRatio
) noexcept;

} // namespace derivean::engine::player
