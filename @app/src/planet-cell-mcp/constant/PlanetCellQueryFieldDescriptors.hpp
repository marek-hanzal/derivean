#pragma once

#include "planet-cell-mcp/schema/PlanetCellQueryFieldDescriptor.hpp"

#include <array>

namespace derivean::application {

inline constexpr std::array<PlanetCellQueryFieldDescriptor, 17> planetCellQueryFieldDescriptors{{
    {PlanetCellQueryField::SurfaceDisplacementMeters, "surfaceDisplacementMeters", "m"},
    {PlanetCellQueryField::AreaSquareMeters, "areaSquareMeters", "m^2"},
    {PlanetCellQueryField::IncidentSolarIrradianceWattsPerSquareMeter, "incidentSolarIrradianceWattsPerSquareMeter",
     "W/m^2"},
    {PlanetCellQueryField::IncidentSolarEnergyJoulesPerSquareMeter, "incidentSolarEnergyJoulesPerSquareMeter", "J/m^2"},
    {PlanetCellQueryField::SilicateMassKilograms, "silicateMassKilograms", "kg"},
    {PlanetCellQueryField::InternalEnergyJoules, "internalEnergyJoules", "J"},
    {PlanetCellQueryField::SpecificInternalEnergyJoulesPerKilogram, "specificInternalEnergyJoulesPerKilogram", "J/kg",
     engine::camera::OrbitalDiagnosticOverlayMode::SpecificInternalEnergy},
    {PlanetCellQueryField::PressurePascals, "pressurePascals", "Pa",
     engine::camera::OrbitalDiagnosticOverlayMode::Pressure},
    {PlanetCellQueryField::PressureAnomalyPascals, "pressureAnomalyPascals", "Pa",
     engine::camera::OrbitalDiagnosticOverlayMode::PressureAnomaly},
    {PlanetCellQueryField::SpeedMetersPerSecond, "speedMetersPerSecond", "m/s",
     engine::camera::OrbitalDiagnosticOverlayMode::FlowSpeed},
    {PlanetCellQueryField::DensityKilogramsPerCubicMeter, "densityKilogramsPerCubicMeter", "kg/m^3",
     engine::camera::OrbitalDiagnosticOverlayMode::Density},
    {PlanetCellQueryField::AdvectedMassFraction, "advectedMassFraction", "1",
     engine::camera::OrbitalDiagnosticOverlayMode::AdvectedMass},
    {PlanetCellQueryField::PotentialTemperatureKelvin, "potentialTemperatureKelvin", "K"},
    {PlanetCellQueryField::ContactTemperatureKelvin, "contactTemperatureKelvin", "K"},
    {PlanetCellQueryField::SilicateVaporKilogramsPerSquareMeter, "silicateVaporKilogramsPerSquareMeter", "kg/m^2"},
    {PlanetCellQueryField::MeltFraction, "meltFraction", "1"},
    {PlanetCellQueryField::UpperLayerBuoyancyMetersPerSecondSquared, "upperLayerBuoyancyMetersPerSecondSquared",
     "m/s^2"},
}};

} // namespace derivean::application
