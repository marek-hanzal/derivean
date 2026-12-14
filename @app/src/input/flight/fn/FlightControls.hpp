#pragma once
#include "camera/schema/FlightMotion.hpp"
#include "input/flight/schema/FlightInput.hpp"
#include <SDL3/SDL_events.h>

namespace derivean::application::input {
// Consume motion up to the event timestamp before changing a held key.
[[nodiscard]] bool flightKey(FlightInput& held, const SDL_KeyboardEvent& event);
[[nodiscard]] engine::camera::FlightMotion flightMovement(FlightInput& held, std::uint64_t nowNanoseconds);
[[nodiscard]] engine::camera::FlightMotion flightLook(const SDL_MouseMotionEvent& motion, bool precise);
[[nodiscard]] engine::camera::FlightMotion flightSpeed(const SDL_MouseWheelEvent& wheel);
} // namespace derivean::application::input
