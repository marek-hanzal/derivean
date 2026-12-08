#pragma once

#include <SDL3/SDL_gpu.h>
#include <glm/mat4x4.hpp>
#include <glm/vec2.hpp>

namespace derivean::render::world {

struct OrbitalGlobeDepthFrame {
    SDL_GPUTexture* texture = nullptr;
    glm::uvec2 sizePixels{};
    glm::dmat4 inverseViewProjection{1.0};
};

} // namespace derivean::render::world
