#pragma once

#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"

#include <glm/vec3.hpp>
#include <span>

namespace derivean::render::world {

// Populates per-cell vector arrows directly from authoritative physical mantle horizontal flow
// velocities (m/s) and highlights upwelling/downwelling regime boundaries and convergence/divergence zones.
void populateMantleFlowOverlays(const simulation::sphere::VoronoiSphereGrid& grid,
                                std::span<const glm::vec3> mantleHorizontalVelocitiesMetersPerSecond,
                                std::span<const double> mantleUpwellingCentimetersPerYear,
                                PlanetSurfaceMap& surfaceMap);

} // namespace derivean::render::world
