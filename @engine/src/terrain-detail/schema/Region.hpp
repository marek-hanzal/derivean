#pragma once
#include "material-geometry/schema/SpaceBox.hpp"
#include "terrain-detail/schema/RegionIdentifier.hpp"
#include "terrain-detail/schema/RegionRevision.hpp"
#include "terrain-detail/schema/Triangle.hpp"
#include <vector>

namespace derivean::engine::terrainDetail {
struct Region {
    RegionIdentifier identifier;
    RegionRevision revision;
    world::Vector3Double originMeters;
    world::SpaceBox bounds;
    std::vector<Triangle> triangles;
};
} // namespace derivean::engine::terrainDetail
