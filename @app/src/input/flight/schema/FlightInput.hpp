#pragma once
#include <SDL3/SDL_scancode.h>
#include <bitset>
#include <cstdint>

namespace derivean::application::input {
struct FlightInput {
    std::bitset<SDL_SCANCODE_COUNT> heldKeys{};
    std::uint64_t lastNanoseconds = 0;
};
} // namespace derivean::application::input
