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
    UpperLayerBuoyancyMetersPerSecondSquared,
};

} // namespace derivean::application
