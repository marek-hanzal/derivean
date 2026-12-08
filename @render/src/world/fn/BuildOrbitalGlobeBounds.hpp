#pragma once

#include "world/type/OrbitalGlobeBoundsNode.hpp"

#include <vector>

namespace derivean::simulation::sphere {
struct VoronoiSphereGrid;
}

namespace derivean::render::world {

std::vector<OrbitalGlobeBoundsNode> buildOrbitalGlobeBounds(
    const derivean::simulation::sphere::VoronoiSphereGrid& grid
);

} // namespace derivean::render::world
