#include "input/flight/fn/FlightControls.hpp"
#include <algorithm>
#include <cmath>

namespace derivean::application::input {
bool flightKey(FlightInput& held, const SDL_KeyboardEvent& event) {
    const bool down = event.type == SDL_EVENT_KEY_DOWN;
    if (down && (event.mod & (SDL_KMOD_GUI | SDL_KMOD_ALT))) {
        return false;
    }
    switch (event.scancode) {
    case SDL_SCANCODE_W:
    case SDL_SCANCODE_S:
    case SDL_SCANCODE_A:
    case SDL_SCANCODE_D:
    case SDL_SCANCODE_SPACE:
    case SDL_SCANCODE_LCTRL:
    case SDL_SCANCODE_RCTRL:
        if (!down || !event.repeat) {
            held.heldKeys.set(event.scancode, down);
        }
        return true;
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
    const auto& keyboard = held.heldKeys;
    const double forward = double(keyboard[SDL_SCANCODE_W]) - double(keyboard[SDL_SCANCODE_S]);
    const double right = double(keyboard[SDL_SCANCODE_D]) - double(keyboard[SDL_SCANCODE_A]);
    const double outward =
        double(keyboard[SDL_SCANCODE_SPACE]) - double(keyboard[SDL_SCANCODE_LCTRL] || keyboard[SDL_SCANCODE_RCTRL]);
    if (forward == 0 && right == 0 && outward == 0) {
        return {};
    }
    return {.forward = forward, .right = right, .outward = outward, .elapsedSeconds = elapsed * 1e-9};
}

engine::camera::FlightMotion flightLook(const SDL_MouseMotionEvent& motion) {
    // Relative motion already measures device motion. Applying drawable density would double sensitivity on Retina.
    constexpr double radiansPerMouseUnit = 0.0025;
    return {.turnRightRadians = motion.xrel * radiansPerMouseUnit, .lookUpRadians = -motion.yrel * radiansPerMouseUnit};
}

engine::camera::FlightMotion flightSpeed(const SDL_MouseWheelEvent& wheel) {
    const double wheelNotches = wheel.direction == SDL_MOUSEWHEEL_FLIPPED ? -wheel.y : wheel.y;
    return {.speedDoublings = std::isfinite(wheelNotches) ? 0.5 * wheelNotches : 0.0};
}
} // namespace derivean::application::input
