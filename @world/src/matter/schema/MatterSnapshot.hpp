#pragma once

#include "matter/schema/MaterialFields.hpp"
#include "matter/schema/SurfaceReference.hpp"
#include "sphere-bvh/schema/SphereBvh.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <memory>

namespace derivean::world {

struct MatterSnapshot {
    std::shared_ptr<const MaterialFields> fields;
    std::shared_ptr<const voronoiSphere::VoronoiSphereGrid> grid;
    sphereBvh::SphereBvh surfaceBvh;
    SurfaceReference reference;
};

using MatterView = std::shared_ptr<const MatterSnapshot>;

} // namespace derivean::world
