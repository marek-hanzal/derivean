#pragma once

#include "regional-surface-geometry/schema/SurfaceChunkSampling.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::world {

[[nodiscard]] glm::dvec3 computeSurfaceChartDirection(const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                      glm::dvec2 positionMeters, double radiusMeters) noexcept;

[[nodiscard]] SurfaceChunkSampling planSurfaceChunkSampling(
    glm::vec4 chunk, const engine::surfaceExplorer::SurfaceRelief& relief,
    const engine::surfaceExplorer::PlanetarySurfaceRelief& planetary,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
    bool ignoreLocalFlow = false) noexcept;

} // namespace derivean::render::world
