#pragma once
#include "local-intersection/schema/ExactLocalMatterPlane.hpp"
#include "local-intersection/schema/LocalMatterPlane.hpp"
#include "material-geometry/schema/MaterialVolume.hpp"
#include "material-geometry/schema/SpaceBox.hpp"
#include <cstdint>

namespace derivean::world {
struct LocalMatterVolume {
    std::uint32_t point;
    SpaceBox bounds;
    double cubicMeters;
    std::array<BoundaryPlane, 4> boundaries;
    std::array<LocalMatterPlane, 4> localPlanes;
    std::array<ExactLocalMatterPlane, 4> exactPlanes;
};
} // namespace derivean::world
