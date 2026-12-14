#pragma once
#include "opaque/schema/OpaqueVertex.hpp"
#include <SDL3/SDL_rect.h>
#include <vector>

namespace derivean::render {
struct OpaqueSurface {
    SDL_Rect viewport;
    std::vector<OpaqueVertex> triangles;
};
} // namespace derivean::render
