#include "input/surface/fn/ApplySurfaceKeyboardMovement.hpp"
#include "input/type/DesktopInputState.hpp"

#include "player/locomotion/fn/StepPlayerLocomotion.hpp"
#include "world/type/SimulationWorldState.hpp"
#include "player/type/PlayerLocomotionCommand.hpp"

namespace derivean::application::input {

void cancelSurfaceSpaceInput(DesktopInputState& inputState) noexcept {
    inputState.lastSurfaceSpacePressTimestampSeconds.reset();
    inputState.jumpQueued = false;
}

void applySurfaceKeyboardMovement(
    SDL_Window* /*mainWindow*/,
    engine::world::SimulationWorldState& worldState,
    DesktopInputState& inputState,
    double frameDeltaSeconds
) {
    if (worldState.activeViewMode != engine::camera::ViewMode::SurfaceVoxels) {
        cancelSurfaceSpaceInput(inputState);
        return;
    }

    const bool* keys = SDL_GetKeyboardState(nullptr);
    const bool shift = keys[SDL_SCANCODE_LSHIFT] || keys[SDL_SCANCODE_RSHIFT];
    const bool control = keys[SDL_SCANCODE_LCTRL] || keys[SDL_SCANCODE_RCTRL];
    const bool space = keys[SDL_SCANCODE_SPACE];
    const bool flying = !worldState.cameraState.isWalkModeEnabled;

    // 1:1 original DeRivean controls (Input.cpp / Player.cpp):
    // - Walk: WASD move, Shift sprint, Ctrl 2x boost, Space jump, double-Space/F fly.
    // - Fly:  WASD 3D look-vector flight, Space/E ascend, Shift/C/Q descend, Ctrl altitude-scaled turbo boost.
    engine::player::PlayerLocomotionCommand command{};
    command.forwardInput =
        ((keys[SDL_SCANCODE_W] || keys[SDL_SCANCODE_UP]) ? 1.0f : 0.0f) -
        ((keys[SDL_SCANCODE_S] || keys[SDL_SCANCODE_DOWN]) ? 1.0f : 0.0f);
    command.rightInput =
        ((keys[SDL_SCANCODE_D] || keys[SDL_SCANCODE_RIGHT]) ? 1.0f : 0.0f) -
        ((keys[SDL_SCANCODE_A] || keys[SDL_SCANCODE_LEFT]) ? 1.0f : 0.0f);
    command.ascendInput = flying
        ? (((space || keys[SDL_SCANCODE_E]) ? 1.0f : 0.0f) -
           ((shift || keys[SDL_SCANCODE_C] || keys[SDL_SCANCODE_Q]) ? 1.0f : 0.0f))
        : ((space ? 1.0f : 0.0f) - (keys[SDL_SCANCODE_C] ? 1.0f : 0.0f));
    command.jumpPressed = inputState.jumpQueued && !flying;
    command.sprintHeld = shift && !flying;
    command.boostHeld = control;
    command.zoomHeld = inputState.zoomHeld;
    inputState.jumpQueued = false;

    engine::player::stepPlayerLocomotion(worldState, command, frameDeltaSeconds);
}

} // namespace derivean::application::input
