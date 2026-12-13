#pragma once

namespace derivean::application {

enum class PlanetCellQueryField {
    AreaSquareMeters,
    IncidentSolarIrradianceWattsPerSquareMeter,
    IncidentSolarEnergyJoulesPerSquareMeter,
    SilicateMassKilograms,
    EnthalpyJoules,
    PotentialTemperatureKelvin,
    MeltFraction,
    ContactTemperatureKelvin,
    SilicateVaporKilogramsPerSquareMeter,
    UpperLayerBuoyancyMetersPerSecondSquared,
};

} // namespace derivean::application
