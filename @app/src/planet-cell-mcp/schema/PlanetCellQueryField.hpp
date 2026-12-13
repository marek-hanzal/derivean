#pragma once

namespace derivean::application {

enum class PlanetCellQueryField {
    AreaSquareMeters,
    SurfaceDisplacementMeters,
    IncidentSolarIrradianceWattsPerSquareMeter,
    IncidentSolarEnergyJoulesPerSquareMeter,
    SilicateMassKilograms,
    InternalEnergyJoules,
    SpecificInternalEnergyJoulesPerKilogram,
    PressurePascals,
    PressureAnomalyPascals,
    SpeedMetersPerSecond,
    DensityKilogramsPerCubicMeter,
    PotentialTemperatureKelvin,
    MeltFraction,
    ContactTemperatureKelvin,
    SilicateVaporKilogramsPerSquareMeter,
    UpperLayerBuoyancyMetersPerSecondSquared,
};

} // namespace derivean::application
