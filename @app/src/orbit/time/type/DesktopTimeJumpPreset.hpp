#pragma once

#include <SDL3/SDL_keycode.h>

namespace derivean::application::orbit {

struct DesktopTimeJumpPreset {
    const char* elementIdentifier;
    SDL_Keycode shortcut;
    double durationSeconds;
};

} // namespace derivean::application::orbit
