#pragma once

#include "camera/type/CameraRay.hpp"
#include "player/type/PlayerLocomotionCommand.hpp"
#include "world/type/SimulationWorldState.hpp"

namespace derivean::engine::player {

inline constexpr float kPlayerWalkSpeedMetersPerSecond = 4.6f;
inline constexpr float kPlayerSprintSpeedMetersPerSecond = 7.2f;
inline constexpr float kPlayerFootBoostMultiplier = 2.0f;
inline constexpr float kPlayerFlySpeedMetersPerSecond = 12.0f;
inline constexpr float kPlayerBoostFlySpeedMetersPerSecond = 75.0f;
inline constexpr float kPlayerJumpSpeedMetersPerSecond = 5.0f;
inline constexpr float kPlayerSwimStrokeSpeedMetersPerSecond = 3.0f;
inline constexpr float kPlayerStepUpHeightMeters = 0.28f;
inline constexpr float kPlayerStickToFloorStepDownMeters = 0.28f;
inline constexpr float kPlayerCapsuleRadiusMeters = 0.32f;
inline constexpr float kPlayerDefaultFovRadians = 1.082104f; // 62 deg
inline constexpr float kPlayerZoomFovRadians = 0.279253f;    // 16 deg

// Minimum feet elevation [m] (above reference sphere planetRadiusMeters) strictly above all possible planetary
// terrain relief + local floor/cliff clearance, above which leaving verified collision patch coverage is provably safe (#120).
float computeSafeUnprobedFlightFeetElevationMeters(
    const world::SimulationWorldState& worldState,
    float localGroundElevationMeters
) noexcept;

// Advances physical player Walk (gravity, jump, step-up, cliff capsule collision, fluid drag/drift)
// or Fly (3D look-vector flight, altitude-scaled Ctrl turbo boost, floor collision) and smooth Z zoom (#110).
void stepPlayerLocomotion(
    world::SimulationWorldState& worldState,
    const PlayerLocomotionCommand& command,
    double frameDeltaSeconds
);

// Evaluates solid capsule support at the foot elevation supplied by the landing probe.
bool hasPlayerSupportAtLandingHeight(const gpu::GpuSurfaceProbeResult& probe) noexcept;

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
