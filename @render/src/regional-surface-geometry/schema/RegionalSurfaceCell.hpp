#pragma once

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/schema/RegionalSurfacePlane.hpp"

#include <array>
#include <cstddef>

namespace derivean::render::world {

struct RegionalSurfaceCell {
    std::array<RegionalSurfacePlane, regionalSurfacePlanesPerCell> planes;
    std::size_t planeCount;
    double elevationMeters;
};

} // namespace derivean::render::world
