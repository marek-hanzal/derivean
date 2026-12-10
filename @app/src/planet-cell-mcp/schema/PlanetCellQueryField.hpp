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
};

} // namespace derivean::application
