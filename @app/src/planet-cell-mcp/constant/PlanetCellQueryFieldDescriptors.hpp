#pragma once

#include "planet-cell-mcp/schema/PlanetCellQueryFieldDescriptor.hpp"

#include <array>

namespace derivean::application {

inline constexpr std::array<PlanetCellQueryFieldDescriptor, 4> planetCellQueryFieldDescriptors{{
    {PlanetCellQueryField::AreaSquareMeters, "areaSquareMeters", "m^2"},
    {PlanetCellQueryField::PolygonSideCount, "polygonSideCount", "1"},
    {PlanetCellQueryField::IncidentSolarIrradianceWattsPerSquareMeter, "incidentSolarIrradianceWattsPerSquareMeter",
     "W/m^2"},
    {PlanetCellQueryField::IncidentSolarEnergyJoulesPerSquareMeter, "incidentSolarEnergyJoulesPerSquareMeter", "J/m^2"},
}};

} // namespace derivean::application
