#pragma once

#include "world/type/SurfaceGrainUniforms.hpp"

namespace derivean::render::world {

[[nodiscard]] SurfaceGrainUniforms buildSurfaceGrainUniforms(double originEastMeters, double originNorthMeters) noexcept;

} // namespace derivean::render::world
