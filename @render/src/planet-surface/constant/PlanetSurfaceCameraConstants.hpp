#pragma once

namespace derivean::render::world {

// Shared reversed-Z camera near plane [meters] for planetary surface rendering, visibility resolve, fluid refraction,
// and volumetric plumes.
inline constexpr float planetSurfaceCameraNearPlaneMeters = 0.06f;

} // namespace derivean::render::world
