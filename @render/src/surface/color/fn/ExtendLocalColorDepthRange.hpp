#pragma once

#include "surface/color/constant/LocalSurfaceColorDepth.hpp"
#include <glm/mat4x4.hpp>

namespace derivean::render::world {

glm::mat4 extendLocalColorDepthRange(glm::mat4 viewProjection) noexcept;

} // namespace derivean::render::world
