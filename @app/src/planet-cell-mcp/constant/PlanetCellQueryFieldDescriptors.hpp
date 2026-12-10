#pragma once

#include "planet-cell-mcp/schema/PlanetCellQueryFieldDescriptor.hpp"

#include <array>

namespace derivean::application {

inline constexpr std::array<PlanetCellQueryFieldDescriptor, 16> planetCellQueryFieldDescriptors{{
    {PlanetCellQueryField::MantlePotentialTemperatureKelvin, "mantlePotentialTemperatureKelvin", "K"},
    {PlanetCellQueryField::LowerMantlePotentialTemperatureKelvin, "lowerMantlePotentialTemperatureKelvin", "K"},
    {PlanetCellQueryField::MantleColumnEnthalpyJoulesPerSquareMeter, "mantleColumnEnthalpyJoulesPerSquareMeter",
     "J/m^2"},
    {PlanetCellQueryField::UpperMantleColumnEnthalpyJoulesPerSquareMeter,
     "upperMantleColumnEnthalpyJoulesPerSquareMeter", "J/m^2"},
    {PlanetCellQueryField::LowerMantleColumnEnthalpyJoulesPerSquareMeter,
     "lowerMantleColumnEnthalpyJoulesPerSquareMeter", "J/m^2"},
    {PlanetCellQueryField::SurfaceTemperatureKelvin, "surfaceTemperatureKelvin", "K"},
    {PlanetCellQueryField::MantleMeltFraction, "mantleMeltFraction", "1"},
    {PlanetCellQueryField::GeothermalHeatFluxWattsPerSquareMeter, "geothermalHeatFluxWattsPerSquareMeter", "W/m^2"},
    {PlanetCellQueryField::CoreMantleBoundaryHeatFluxAtSurfaceWattsPerSquareMeter,
     "coreMantleBoundaryHeatFluxAtSurfaceWattsPerSquareMeter", "W/m^2"},
    {PlanetCellQueryField::AbsorbedSolarFluxWattsPerSquareMeter, "absorbedSolarFluxWattsPerSquareMeter", "W/m^2"},
    {PlanetCellQueryField::OutgoingLongwaveFluxWattsPerSquareMeter, "outgoingLongwaveFluxWattsPerSquareMeter", "W/m^2"},
    {PlanetCellQueryField::ThermalLithosphereThicknessMeters, "thermalLithosphereThicknessMeters", "m"},
    {PlanetCellQueryField::MantleDynamicViscosityPascalSeconds, "mantleDynamicViscosityPascalSeconds", "Pa*s"},
    {PlanetCellQueryField::MantleConvectionPotentialPascals, "mantleConvectionPotentialPascals", "Pa"},
    {PlanetCellQueryField::MantleHorizontalSpeedMetersPerSecond, "mantleHorizontalSpeedMetersPerSecond", "m/s"},
    {PlanetCellQueryField::MantleUpwellingVelocityMetersPerSecond, "mantleUpwellingVelocityMetersPerSecond", "m/s"},
}};

} // namespace derivean::application
