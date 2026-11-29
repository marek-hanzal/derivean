#pragma once

#include "game/type/Frame.hpp"
#include "sky/type/GpuUniforms.hpp"

#include <span>

namespace derivean::render {

void applyLavaLight(SkyUniforms& sky, const Frame& frame, Position renderOrigin, std::span<const LavaLightPatch> flows);

} // namespace derivean::render
