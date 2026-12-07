#pragma once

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

// Advances physical player Walk (gravity, jump, step-up, cliff capsule collision, fluid drag/drift)
// or Fly (3D look-vector flight, altitude-scaled Ctrl turbo boost, floor collision) and smooth Z zoom (#110).
void stepPlayerLocomotion(
    world::SimulationWorldState& worldState,
    const PlayerLocomotionCommand& command,
    double frameDeltaSeconds
);

// Instant Shift+Left-Click teleport onto the currently aimed surface crosshair target (#110).
bool teleportPlayerToCrosshairTarget(world::SimulationWorldState& worldState);

} // namespace derivean::engine::player
