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
};

} // namespace derivean::application
