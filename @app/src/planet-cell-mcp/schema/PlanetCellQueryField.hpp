#pragma once

namespace derivean::application {

enum class PlanetCellQueryField {
    MantlePotentialTemperatureKelvin,
    LowerMantlePotentialTemperatureKelvin,
    MantleColumnEnthalpyJoulesPerSquareMeter,
    UpperMantleColumnEnthalpyJoulesPerSquareMeter,
    LowerMantleColumnEnthalpyJoulesPerSquareMeter,
    SurfaceTemperatureKelvin,
    MantleMeltFraction,
    GeothermalHeatFluxWattsPerSquareMeter,
    CoreMantleBoundaryHeatFluxAtSurfaceWattsPerSquareMeter,
    AbsorbedSolarFluxWattsPerSquareMeter,
    OutgoingLongwaveFluxWattsPerSquareMeter,
    ThermalLithosphereThicknessMeters,
    MantleDynamicViscosityPascalSeconds,
    MantleConvectionPotentialPascals,
    MantleHorizontalSpeedMetersPerSecond,
    MantleUpwellingVelocityMetersPerSecond,
    LithosphereStressPascals,
    LithosphereYieldStrengthPascals,
    LithosphereDamage,
    PlateSpeedMetersPerSecond,
    OceanicBasaltMassPerSquareMeter,
    ContinentalFelsicMassPerSquareMeter,
    SedimentMassPerSquareMeter,
    CrustThicknessMeters,
    ContinentalCrustFraction,
    MeanCrustDensityKilogramsPerCubicMeter,
    LithosphereAgeSeconds,
    HotspotVolcanicFluxKilogramsPerSquareMeterSecond,
    ArcMagmatismFluxKilogramsPerSquareMeterSecond,
    OrogenicThickeningRateMetersPerSecond,
};

} // namespace derivean::application
