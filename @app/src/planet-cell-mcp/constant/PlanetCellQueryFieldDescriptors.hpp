#pragma once

#include "planet-cell-mcp/schema/PlanetCellQueryFieldDescriptor.hpp"

#include <array>

namespace derivean::application {

inline constexpr std::array<PlanetCellQueryFieldDescriptor, 11> planetCellQueryFieldDescriptors{{
    {PlanetCellQueryField::AreaSquareMeters, "areaSquareMeters", "m^2"},
    {PlanetCellQueryField::PolygonSideCount, "polygonSideCount", "1"},
    {PlanetCellQueryField::IncidentSolarIrradianceWattsPerSquareMeter, "incidentSolarIrradianceWattsPerSquareMeter",
     "W/m^2"},
    {PlanetCellQueryField::IncidentSolarEnergyJoulesPerSquareMeter, "incidentSolarEnergyJoulesPerSquareMeter", "J/m^2"},
    {PlanetCellQueryField::SilicateMassKilograms, "silicateMassKilograms", "kg"},
    {PlanetCellQueryField::EnthalpyJoules, "enthalpyJoules", "J"},
    {PlanetCellQueryField::PotentialTemperatureKelvin, "potentialTemperatureKelvin", "K"},
    {PlanetCellQueryField::MeltFraction, "meltFraction", "1"},
    {PlanetCellQueryField::PeakConvectiveFluxWattsPerSquareMeter, "peakConvectiveFluxWattsPerSquareMeter", "W/m^2"},
    {PlanetCellQueryField::PeakSpeedMetersPerSecond, "peakSpeedMetersPerSecond", "m/s"},
    {PlanetCellQueryField::UpperLayerBuoyancyMetersPerSecondSquared, "upperLayerBuoyancyMetersPerSecondSquared",
     "m/s^2"},
}};

} // namespace derivean::application
