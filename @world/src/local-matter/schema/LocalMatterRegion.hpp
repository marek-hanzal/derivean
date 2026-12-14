#pragma once
#include "local-intersection/schema/LocalMatterVolume.hpp"
#include "matter-exposure/schema/LocalMatterBoundary.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"

namespace derivean::world {
struct LocalMatterRegion {
    MatterView view;
    SpaceBox bounds;
    std::vector<LocalMatterVolume> volumes;
    LocalMatterBoundary boundary;
};
} // namespace derivean::world
