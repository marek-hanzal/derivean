#pragma once

#include "planet-cell-mcp/schema/PlanetCellQueryFieldDescriptor.hpp"

#include <array>

namespace derivean::application {

inline constexpr std::array<PlanetCellQueryFieldDescriptor, 39> planetCellQueryFieldDescriptors{{
    {PlanetCellQueryField::MantlePotentialTemperatureKelvin, "mantlePotentialTemperatureKelvin", "K"},
    {PlanetCellQueryField::LowerMantlePotentialTemperatureKelvin, "lowerMantlePotentialTemperatureKelvin", "K"},
    {PlanetCellQueryField::MantleColumnEnthalpyJoulesPerSquareMeter, "mantleColumnEnthalpyJoulesPerSquareMeter",
     "J/m^2"},
    {PlanetCellQueryField::UpperMantleColumnEnthalpyJoulesPerSquareMeter,
     "upperMantleColumnEnthalpyJoulesPerSquareMeter", "J/m^2"},
    {PlanetCellQueryField::LowerMantleColumnEnthalpyJoulesPerSquareMeter,
     "lowerMantleColumnEnthalpyJoulesPerSquareMeter", "J/m^2"},
    {PlanetCellQueryField::UpperMantleColumnMassKilogramsPerSquareMeter, "upperMantleColumnMassKilogramsPerSquareMeter",
     "kg/m^2"},
    {PlanetCellQueryField::UpperMantleRadiogenicMassPerSquareMeter, "upperMantleRadiogenicMassPerSquareMeter",
     "kg/m^2"},
    {PlanetCellQueryField::LowerMantleRadiogenicMassPerSquareMeter, "lowerMantleRadiogenicMassPerSquareMeter",
     "kg/m^2"},
    {PlanetCellQueryField::SurfaceTemperatureKelvin, "surfaceTemperatureKelvin", "K"},
    {PlanetCellQueryField::MantleMeltFraction, "mantleMeltFraction", "1"},
    {PlanetCellQueryField::GeothermalHeatFluxWattsPerSquareMeter, "geothermalHeatFluxWattsPerSquareMeter", "W/m^2"},
    {PlanetCellQueryField::MantleToCrustHeatFluxWattsPerSquareMeter, "mantleToCrustHeatFluxWattsPerSquareMeter",
     "W/m^2"},
    {PlanetCellQueryField::CoreMantleBoundaryHeatFluxAtSurfaceWattsPerSquareMeter,
     "coreMantleBoundaryHeatFluxAtSurfaceWattsPerSquareMeter", "W/m^2"},
    {PlanetCellQueryField::AbsorbedSolarFluxWattsPerSquareMeter, "absorbedSolarFluxWattsPerSquareMeter", "W/m^2"},
    {PlanetCellQueryField::OutgoingLongwaveFluxWattsPerSquareMeter, "outgoingLongwaveFluxWattsPerSquareMeter", "W/m^2"},
    {PlanetCellQueryField::ThermalLithosphereThicknessMeters, "thermalLithosphereThicknessMeters", "m"},
    {PlanetCellQueryField::MantleDynamicViscosityPascalSeconds, "mantleDynamicViscosityPascalSeconds", "Pa*s"},
    {PlanetCellQueryField::MantleConvectionPotentialPascals, "mantleConvectionPotentialPascals", "Pa"},
    {PlanetCellQueryField::MantleHorizontalSpeedMetersPerSecond, "mantleHorizontalSpeedMetersPerSecond", "m/s"},
    {PlanetCellQueryField::MantleUpwellingVelocityMetersPerSecond, "mantleUpwellingVelocityMetersPerSecond", "m/s"},
    {PlanetCellQueryField::LithosphereStressPascals, "lithosphereStressPascals", "Pa"},
    {PlanetCellQueryField::LithosphereYieldStrengthPascals, "lithosphereYieldStrengthPascals", "Pa"},
    {PlanetCellQueryField::LithosphereDamage, "lithosphereDamage", "1"},
    {PlanetCellQueryField::PlateSpeedMetersPerSecond, "plateSpeedMetersPerSecond", "m/s"},
    {PlanetCellQueryField::OceanicBasaltMassPerSquareMeter, "oceanicBasaltMassPerSquareMeter", "kg/m^2"},
    {PlanetCellQueryField::ContinentalFelsicMassPerSquareMeter, "continentalFelsicMassPerSquareMeter", "kg/m^2"},
    {PlanetCellQueryField::SedimentMassPerSquareMeter, "sedimentMassPerSquareMeter", "kg/m^2"},
    {PlanetCellQueryField::CrustThicknessMeters, "crustThicknessMeters", "m"},
    {PlanetCellQueryField::ContinentalCrustFraction, "continentalCrustFraction", "1"},
    {PlanetCellQueryField::MeanCrustDensityKilogramsPerCubicMeter, "meanCrustDensityKilogramsPerCubicMeter", "kg/m^3"},
    {PlanetCellQueryField::LithosphereAgeSeconds, "lithosphereAgeSeconds", "s"},
    {PlanetCellQueryField::HotspotVolcanicFluxKilogramsPerSquareMeterSecond,
     "hotspotVolcanicFluxKilogramsPerSquareMeterSecond", "kg/(m^2*s)"},
    {PlanetCellQueryField::ArcMagmatismFluxKilogramsPerSquareMeterSecond,
     "arcMagmatismFluxKilogramsPerSquareMeterSecond", "kg/(m^2*s)"},
    {PlanetCellQueryField::OrogenicThickeningRateMetersPerSecond, "orogenicThickeningRateMetersPerSecond", "m/s"},
    {PlanetCellQueryField::CrustColumnEnthalpyJoulesPerSquareMeter, "crustColumnEnthalpyJoulesPerSquareMeter", "J/m^2"},
    {PlanetCellQueryField::CrustRadiogenicMassPerSquareMeter, "crustRadiogenicMassPerSquareMeter", "kg/m^2"},
    {PlanetCellQueryField::CrustMeanTemperatureKelvin, "crustMeanTemperatureKelvin", "K"},
    {PlanetCellQueryField::CrustRadiogenicHeatFluxWattsPerSquareMeter, "crustRadiogenicHeatFluxWattsPerSquareMeter",
     "W/m^2"},
    {PlanetCellQueryField::SlabCoolingHeatFluxWattsPerSquareMeter, "slabCoolingHeatFluxWattsPerSquareMeter", "W/m^2"},
}};

} // namespace derivean::application
