#pragma once

#include "camera/type/Camera.hpp"
#include "game/type/Frame.hpp"
#include "sky/type/GpuUniforms.hpp"

#include <SDL3/SDL_rect.h>

#include <optional>

namespace derivean::render {

VolcanoGpu volcanoGpu(const GeodynamicFrame& event, const CameraMatrices& camera);
std::optional<SDL_Rect> volcanoScissor(const VolcanoGpu& volcano, const CameraMatrices& camera,
                                      float planetRadius, int width, int height);

} // namespace derivean::render
