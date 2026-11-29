#pragma once

#include "game/type/Command.hpp"
#include "sky/fn/SkyLight.hpp"

#include <SDL3/SDL.h>

namespace derivean::app {

struct InputState {
    float yaw{0.0f};
    float pitch{-0.08f};
    bool menuOpen{false};
    bool showPerf{false};
    bool plainShading{false};
    bool zoomToggle{false};
    bool zoomHold{false};
    derivean::render::FlashlightMode flashlight{derivean::render::FlashlightMode::Off};

    double timeRate{1.0};
    double queuedTimeJump{0.0};
    bool queuedFlyToggle{false};
    bool queuedDig{false};
    bool queuedPlace{false};
    bool queuedTeleportAim{false};
    bool quitRequested{false};
};

// Processes one SDL3 event (mouse look, hotkeys, menu/cursor toggles).
void handleInputEvent(InputState& in, const SDL_Event& ev, SDL_Window* window);

// Polls continuous keyboard state and emits one authoritative `@engine::Command` for this tick.
derivean::Command buildEngineCommand(InputState& in, double dt);

// Computes effective vertical FOV (smoothly supports telephoto binoculars zoom).
float targetFovDeg(const InputState& in);

} // namespace derivean::app
