#pragma once

#include "spherical-multigrid/schema/SphericalGridHierarchy.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

namespace derivean::simulation::sphericalMultigrid::detail {

[[nodiscard]] SphericalHierarchyTransfer buildSphericalHierarchyLevelTransfer(
    const world::voronoiSphere::VoronoiSphereGrid& coarseGrid, const world::voronoiSphere::VoronoiSphereGrid& fineGrid);

} // namespace derivean::simulation::sphericalMultigrid::detail
