#pragma once

#include "surface/geometry/type/SphereSurfaceTileKey.hpp"

namespace derivean::simulation::surface {

struct SphereSurfaceTileSample {
    SphereSurfaceTileKey key;
    std::uint32_t halfCellCoordinateU;
    std::uint32_t halfCellCoordinateV;
};

} // namespace derivean::simulation::surface
