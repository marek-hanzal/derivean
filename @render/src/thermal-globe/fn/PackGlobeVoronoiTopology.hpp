#pragma once

#include "thermal-globe/schema/PackedGlobeVoronoiTopology.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

namespace derivean::render::world {

[[nodiscard]] PackedGlobeVoronoiTopology packGlobeVoronoiTopology(
    const derivean::world::voronoiSphere::VoronoiSphereGrid& grid);

} // namespace derivean::render::world
