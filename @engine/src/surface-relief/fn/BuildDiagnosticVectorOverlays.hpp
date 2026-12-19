#pragma once

#include "planet-columns/schema/PlanetColumns.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <glm/vec4.hpp>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::surfaceExplorer {

[[nodiscard]] std::vector<glm::vec4> buildPlateVelocityVectorOverlay(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const simulation::planetColumns::PlanetColumns* columns,
    core::WorkQueue* workQueue = nullptr);

[[nodiscard]] std::vector<glm::vec4> buildSlabPullVectorOverlay(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const simulation::planetColumns::PlanetColumns* columns,
    core::WorkQueue* workQueue = nullptr);

[[nodiscard]] std::vector<glm::vec4> buildRidgePushVectorOverlay(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, double meanSurfaceRadiusMeters,
    const simulation::planetColumns::PlanetColumns* columns, core::WorkQueue* workQueue = nullptr);

[[nodiscard]] std::vector<glm::vec4> buildMantleVelocityVectorOverlay(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const simulation::planetColumns::PlanetColumns* columns,
    core::WorkQueue* workQueue = nullptr);

} // namespace derivean::engine::surfaceExplorer
