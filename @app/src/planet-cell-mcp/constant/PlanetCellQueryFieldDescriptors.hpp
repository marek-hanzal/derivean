#pragma once

#include "planet-cell-mcp/schema/PlanetCellQueryFieldDescriptor.hpp"

#include <array>

namespace derivean::application {

inline constexpr std::array<PlanetCellQueryFieldDescriptor, 2> planetCellQueryFieldDescriptors{{
    {PlanetCellQueryField::AreaSquareMeters, "areaSquareMeters", "m^2"},
    {PlanetCellQueryField::PolygonSideCount, "polygonSideCount", "1"},
}};

} // namespace derivean::application
