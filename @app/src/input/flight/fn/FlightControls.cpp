#include "input/flight/fn/FlightControls.hpp"
#include <algorithm>
#include <numbers>

namespace derivean::application::input {
bool flightKey(FlightInput& held, const SDL_KeyboardEvent& event) {
    const bool down = event.type == SDL_EVENT_KEY_DOWN;
    if (down && (event.mod & (SDL_KMOD_GUI | SDL_KMOD_ALT))) {
        return false;
    }
    const auto set = [&](bool& pressed) {
        if (!down || !event.repeat) {
            pressed = down;
        }
        return true;
    };
    switch (event.scancode) {
    case SDL_SCANCODE_W:
        return set(held.forward);
    case SDL_SCANCODE_S:
        return set(held.backward);
    case SDL_SCANCODE_A:
        return set(held.left);
    case SDL_SCANCODE_D:
        return set(held.right);
    case SDL_SCANCODE_SPACE:
        return set(held.rise);
    case SDL_SCANCODE_LCTRL:
        return set(held.leftControl);
    case SDL_SCANCODE_RCTRL:
        return set(held.rightControl);
    default:
        return false;
    }
}

engine::camera::FlightMotion flightMovement(FlightInput& held, std::uint64_t nowNanoseconds) {
    if (nowNanoseconds <= held.lastNanoseconds) {
        return {};
    }
    // Bound a hitch or desktop suspension. Never use the planet's clock to drive navigation.
    constexpr std::uint64_t maximumNanoseconds = 100'000'000;
    const auto elapsed = std::min(maximumNanoseconds, nowNanoseconds - held.lastNanoseconds);
    held.lastNanoseconds = nowNanoseconds;
    const bool descend = held.leftControl || held.rightControl;
    if (held.forward == held.backward && held.left == held.right && held.rise == descend) {
        return {};
    }
    return {.forward = static_cast<double>(held.forward - held.backward),
            .right = static_cast<double>(held.right - held.left),
            .outward = static_cast<double>(held.rise - descend),
            .elapsedSeconds = elapsed * 1e-9};
}

engine::camera::FlightMotion flightLook(const SDL_MouseMotionEvent& motion) {
    // Relative motion already measures device motion. Applying drawable density would double sensitivity on Retina.
    constexpr double radiansPerUnit = std::numbers::pi / 1200;
    return {.turnRightRadians = motion.xrel * radiansPerUnit, .lookUpRadians = -motion.yrel * radiansPerUnit};
}

engine::camera::FlightMotion flightSpeed(const SDL_MouseWheelEvent& wheel) {
    return {.speedDoublings = wheel.direction == SDL_MOUSEWHEEL_FLIPPED ? -wheel.y : wheel.y};
}
} // namespace derivean::application::input
