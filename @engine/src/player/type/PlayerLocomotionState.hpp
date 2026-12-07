#pragma once

namespace derivean::engine::player {

// Persistent physical locomotion state for Walk/Jump/Gravity/Collision and Fly modes (#110).
struct PlayerLocomotionState {
    float verticalVelocityMetersPerSecond = 0.0f;
    bool isGrounded = true;
    float currentFieldOfViewRadians = 1.082104f; // 62 deg default matching original DeRivean
};

} // namespace derivean::engine::player
