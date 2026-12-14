#pragma once
#include "material-geometry/schema/SectionInequality.hpp"
#include "material-geometry/schema/SpaceBox.hpp"
#include "matter-section/schema/SectionCoordinate.hpp"
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::world {
struct ExposedMatterSurface {
    std::uint32_t point;
    SpaceBox planetBounds;
    std::size_t heightAxis;
    double inwardHeight;
    SectionInequality heightMeters;
    double areaScale;
    std::vector<std::vector<SectionCoordinate>> polygons;
};
} // namespace derivean::world
