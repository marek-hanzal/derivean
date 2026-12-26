#pragma once

#include "planet-surface/schema/MagmaCrustShaderUniforms.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

namespace derivean::render::world {

// Builds double-precision pre-split Voronoi lattice anchor uniforms matching CPU EvaluateMagmaOceanCrust bit-for-bit.
// Returns an inactive zeroed uniform block when no molten silicate crust is active on the current planet.
[[nodiscard]] MagmaCrustShaderUniforms buildMagmaCrustShaderUniforms(
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
    const engine::surfaceExplorer::SurfaceRelief* relief) noexcept;

} // namespace derivean::render::world
