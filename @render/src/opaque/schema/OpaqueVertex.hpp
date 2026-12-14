#pragma once
#include <SDL3/SDL_pixels.h>
#include <array>

namespace derivean::render {
struct OpaqueVertex {
    std::array<float, 3> clipPosition;
    SDL_FColor displayColor;
};
} // namespace derivean::render
