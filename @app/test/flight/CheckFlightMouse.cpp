#include "flight/CheckFlightMouse.hpp"
#include "input/flight/service/FlightMouse.hpp"
#include <SDL3/SDL_error.h>
#include <SDL3/SDL_mouse.h>
#include <stdexcept>

namespace derivean::application::test {
namespace {
bool SDLCALL failFirstRelease(SDL_Window* window, bool enabled) {
    static bool firstRelease = false;
    if (enabled) {
        firstRelease = true;
    } else if (firstRelease) {
        firstRelease = false;
        return SDL_SetError("Injected first release failure");
    }
    return SDL_SetWindowRelativeMouseMode(window, enabled);
}
} // namespace

void checkFlightMouse(SDL_WindowID window) {
    auto* target = SDL_GetWindowFromID(window);
    input::FlightMouse mouse(failFirstRelease);
    if (!target || !mouse.capture(window) || !mouse.looking() || !SDL_GetWindowRelativeMouseMode(target)) {
        throw std::runtime_error("Flight pointer capture failed");
    }
    mouse.release();
    if (!mouse.captured() || mouse.looking() || mouse.capture(window) || !SDL_GetWindowRelativeMouseMode(target)) {
        throw std::runtime_error("A failed release either lost the relative pointer or permitted another turn");
    }
    mouse.release();
    if (mouse.captured() || mouse.looking() || SDL_GetWindowRelativeMouseMode(target)) {
        throw std::runtime_error("Retry did not return the relative pointer to the interface");
    }
}
} // namespace derivean::application::test
