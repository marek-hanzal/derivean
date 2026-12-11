#pragma once

namespace derivean::simulation::secularThermal {

// Hoisted single-owner constitutive coefficients for surface outgoing longwave radiation
// and mantle-to-surface geothermal heat transfer at fixed (mantlePotentialTemperature, meltFraction).
struct MantleSurfaceExchangeParameters {
    double mantlePotentialTemperatureKelvin = 0.0;
    double radiativeCoefficientWattsPerSquareMeterKelvinFourth = 0.0;
    double conductiveFloorConductanceWattsPerSquareMeterKelvin = 0.0;
    double solidFluxPrefactorWattsPerSquareMeter = 0.0;
    double solidFluxExponent = 1.0;
    double inverseReferenceTemperatureDifferenceKelvin = 1.0;
    double magmaConvectiveSlopeWattsPerSquareMeterKelvin = 0.0;
};

} // namespace derivean::simulation::secularThermal
