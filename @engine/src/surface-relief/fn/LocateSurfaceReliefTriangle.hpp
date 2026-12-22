#pragma once

#include "surface-relief/schema/LocatedPlanetaryDelaunayTriangle.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"
#include "surface-relief/schema/SingleDelaunayTriangleRegion.hpp"

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

[[nodiscard]] LocatedPlanetaryDelaunayTriangle locatePlanetaryDelaunayTriangleWithHint(
    const PlanetarySurfaceRelief& relief, glm::dvec3 surfaceDirection, std::uint32_t& hintTriangleIndex,
    bool elevationOnly = false, const SingleDelaunayTriangleRegion* singleTriangleRegion = nullptr) noexcept;

} // namespace derivean::engine::surfaceExplorer
