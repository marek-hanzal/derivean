#pragma once

#include "planet-surface/schema/OceanWaveFieldFrameData.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-explorer/schema/SurfaceExplorerView.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

namespace derivean::render::world {

class OceanWaveFieldTextures;

// Resolves the authoritative planetary sea state near the observer (probing forward/side coastal ocean directions when
// standing on dry land or shallow surf), exports the 64x64 two-scale JONSWAP GPU tiles, and builds matching uniforms.
[[nodiscard]] OceanWaveFieldFrameData buildOceanWaveFieldFrameData(
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceExplorerView& view,
    double radiusMeters, const engine::surfaceExplorer::SurfaceRelief* relief,
    const OceanWaveFieldTextures* uploadedTextures = nullptr) noexcept;

} // namespace derivean::render::world
