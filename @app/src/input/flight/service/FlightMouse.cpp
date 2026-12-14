#include "input/flight/service/FlightMouse.hpp"
#include <SDL3/SDL_error.h>
#include <SDL3/SDL_mouse.h>
#include <cstdio>

namespace derivean::application::input {
FlightMouse::~FlightMouse() {
    release();
}

bool FlightMouse::capture(SDL_WindowID window) {
    if (window_) {
        return true;
    }
    auto* target = SDL_GetWindowFromID(window);
    if (!target || !SDL_SetWindowRelativeMouseMode(target, true)) {
        return false;
    }
    window_ = target;
    return true;
}

bool FlightMouse::captured() const noexcept {
    return window_ != nullptr;
}

void FlightMouse::release() noexcept {
    if (window_ && !SDL_SetWindowRelativeMouseMode(window_, false)) {
        std::fprintf(stderr, "[desktop] Could not release the flight pointer: %s\n", SDL_GetError());
    }
    window_ = nullptr;
}
} // namespace derivean::application::input
