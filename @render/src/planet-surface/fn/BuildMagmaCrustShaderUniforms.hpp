#pragma once

#include "planet-surface/schema/MagmaCrustShaderUniforms.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

namespace derivean::render::world {

// Builds double-precision pre-split Voronoi lattice anchor uniforms for GPU melt-crust evaluation (bit-exact
// 64-bit SplitMix64 lattice hashes; float32 multi-scale thermal field parity with CPU EvaluateMagmaOceanCrust).
// Returns an inactive zeroed uniform block when no molten silicate crust is active on the current planet.
[[nodiscard]] MagmaCrustShaderUniforms buildMagmaCrustShaderUniforms(
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
    const engine::surfaceExplorer::SurfaceRelief* relief, double fallbackElapsedSeconds = 0.0) noexcept;

} // namespace derivean::render::world
