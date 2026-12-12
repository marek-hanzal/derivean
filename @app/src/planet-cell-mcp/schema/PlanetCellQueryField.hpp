#pragma once

namespace derivean::application {

enum class PlanetCellQueryField {
    AreaSquareMeters,
    PolygonSideCount,
    IncidentSolarIrradianceWattsPerSquareMeter,
    IncidentSolarEnergyJoulesPerSquareMeter,
    SilicateMassKilograms,
    EnthalpyJoules,
    PotentialTemperatureKelvin,
    MeltFraction,
    UpperLayerBuoyancyMetersPerSecondSquared,
    PeakConvectiveFluxWattsPerSquareMeter,
    PeakSpeedMetersPerSecond,
};

} // namespace derivean::application
