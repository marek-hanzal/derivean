#pragma once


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

} // namespace derivean::engine::player
