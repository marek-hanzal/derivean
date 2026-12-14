#include "flight/CheckFlightInput.hpp"
#include "input/flight/fn/FlightControls.hpp"
#include <cmath>
#include <numbers>
#include <stdexcept>

namespace derivean::application::test {
void checkFlightInput() {
    input::FlightInput held;
    SDL_KeyboardEvent event{};
    const auto key = [&](SDL_Scancode code, SDL_EventType type = SDL_EVENT_KEY_DOWN) {
        event.type = type;
        event.scancode = code;
        if (!input::flightKey(held, event)) {
            throw std::runtime_error("Unhandled flight key");
        }
    };
    (void)input::flightMovement(held, 100'000'000);
    key(SDL_SCANCODE_W);
    key(SDL_SCANCODE_D);
    key(SDL_SCANCODE_E);
    const auto movement = input::flightMovement(held, 108'000'000);
    if (movement.forward != 1 || movement.right != 1 || movement.outward != 1 || movement.elapsedSeconds != 0.008) {
        throw std::runtime_error("Held axes or 8 ms event interval lost");
    }
    key(SDL_SCANCODE_S);
    key(SDL_SCANCODE_A);
    key(SDL_SCANCODE_Q);
    if (input::flightMovement(held, 109'000'000).elapsedSeconds != 0) {
        throw std::runtime_error("Opposite flight keys did not cancel");
    }
    event.mod = SDL_KMOD_CTRL;
    key(SDL_SCANCODE_W, SDL_EVENT_KEY_UP);
    key(SDL_SCANCODE_D, SDL_EVENT_KEY_UP);
    key(SDL_SCANCODE_E, SDL_EVENT_KEY_UP);
    const auto reverse = input::flightMovement(held, 2'000'000'000);
    if (reverse.forward != -1 || reverse.right != -1 || reverse.outward != -1 || reverse.elapsedSeconds != 0.1) {
        throw std::runtime_error("Stuck modified key release or unbounded movement after a stall");
    }
    held = {};
    event.mod = SDL_KMOD_NONE;
    event.repeat = true;
    key(SDL_SCANCODE_W);
    if (input::flightMovement(held, 2'010'000'000).elapsedSeconds != 0) {
        throw std::runtime_error("Key repeat restarted movement after input reset");
    }
    SDL_MouseMotionEvent motion{};
    motion.xrel = 600;
    motion.yrel = 300;
    const auto normal = input::flightLook(motion, false);
    const auto precise = input::flightLook(motion, true);
    if (std::abs(normal.turnRightRadians - std::numbers::pi / 2) > 1e-15 ||
        std::abs(normal.lookUpRadians + std::numbers::pi / 4) > 1e-15 ||
        precise.turnRightRadians * 4 != normal.turnRightRadians || precise.lookUpRadians * 4 != normal.lookUpRadians) {
        throw std::runtime_error("Flight pointer direction or precision modifier changed");
    }
    SDL_MouseWheelEvent wheel{};
    wheel.y = 0.25f;
    const double forward = input::flightSpeed(wheel).speedDoublings;
    wheel.direction = SDL_MOUSEWHEEL_FLIPPED;
    if (forward != 0.25 || input::flightSpeed(wheel).speedDoublings != -forward) {
        throw std::runtime_error("Lost fractional or flipped speed change");
    }
}
} // namespace derivean::application::test
