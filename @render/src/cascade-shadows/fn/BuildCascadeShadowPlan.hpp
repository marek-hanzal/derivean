#pragma once

#include "cascade-shadows/schema/CascadeShadowFramePlan.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "surface-explorer/schema/SurfaceExplorerView.hpp"

#include <glm/vec3.hpp>

namespace derivean::render::world {

// Computes texel-snapped, rotation-invariant orthographic light-space matrices for the 3 directional shadow cascades.
// Selects Sun when solar disc sits above horizon (> -0.04), else Moon when above horizon (> -0.02) and illuminated,
// else marks shadowPassActive = false so dark nights skip all 3 shadow render passes cleanly.
[[nodiscard]] CascadeShadowFramePlan buildCascadeShadowFramePlan(
    const engine::surfaceExplorer::SurfaceExplorerView& explorerView, const glm::dvec3& cameraViewUp,
    float verticalFieldOfViewRadians, float aspectRatio, const PlanetSurfaceUniforms& surfaceUniforms) noexcept;

} // namespace derivean::render::world
