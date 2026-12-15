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
        return looking() && window_ == SDL_GetWindowFromID(window);
    }
    auto* target = SDL_GetWindowFromID(window);
    if (!target || !setRelativeMode_(target, true)) {
        return false;
    }
    window_ = target;
    return true;
}

bool FlightMouse::captured() const noexcept {
    return window_ != nullptr;
}

bool FlightMouse::looking() const noexcept {
    return captured() && !releasePending_;
}

void FlightMouse::release() noexcept {
    if (!window_) {
        return;
    }
    if (!setRelativeMode_(window_, false)) {
        // SDL can leave relative mode enabled. Retain the handle for the next desktop iteration.
        if (!releasePending_) {
            std::fprintf(stderr, "[desktop] Could not release the flight pointer: %s\n", SDL_GetError());
        }
        releasePending_ = true;
        return;
    }
    releasePending_ = false;
    window_ = nullptr;
}
} // namespace derivean::application::input
