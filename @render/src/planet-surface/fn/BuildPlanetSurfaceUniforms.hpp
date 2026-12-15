#pragma once

#include "planet-surface/schema/PlanetSurfaceSkyUniforms.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "space-sky/schema/SpaceSkyLayout.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-explorer/schema/SurfaceExplorerView.hpp"

#include <glm/vec3.hpp>

namespace derivean::render::world {

[[nodiscard]] PlanetSurfaceUniforms buildPlanetSurfaceUniforms(const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                               const engine::surfaceExplorer::SurfaceExplorerView& view,
                                                               const glm::dvec3& viewUp, double radiusMeters,
                                                               float aspectRatio, float verticalFieldOfView,
                                                               const SpaceSkyLayout& skyLayout,
                                                               const PlanetSurfaceDrawOptions& options) noexcept;

[[nodiscard]] PlanetSurfaceSkyUniforms buildPlanetSurfaceSkyUniforms(
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceExplorerView& view,
    const glm::dvec3& viewUp, double radiusMeters, float tangentHalfAngle, float aspectRatio,
    const SpaceSkyLayout& skyLayout, const PlanetSurfaceDrawOptions& options) noexcept;

} // namespace derivean::render::world
