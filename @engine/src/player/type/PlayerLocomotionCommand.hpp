#pragma once

namespace derivean::engine::player {

// Frame locomotion input command matching original DeRivean controls (Player.cpp / Input.cpp, #110).
struct PlayerLocomotionCommand {
    float forwardInput = 0.0f; // +1 = W (forward), -1 = S (back)
    float rightInput = 0.0f;   // +1 = D (right), -1 = A (left)
    float ascendInput = 0.0f;  // +1 = Space, -1 = Shift (Fly) / C (Swim/Fly)
    bool jumpPressed = false;
    bool sprintHeld = false;   // Shift in Walk mode
    bool boostHeld = false;    // Ctrl in Walk (2x) or Fly (turbo boost)
    bool zoomHeld = false;     // Hold Z for 16 deg telescope zoom
};

} // namespace derivean::engine::player
