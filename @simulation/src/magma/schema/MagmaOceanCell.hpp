#pragma once

#include "chemistry/schema/ElementMasses.hpp"

namespace derivean::simulation::magma {

// Mass includes dissolved elements. Temperature and local melt fraction
// are mass-weighted over the entire column.
struct MagmaOceanCell {
    double silicateMassKilograms = 0.0;
    double enthalpyJoules = 0.0;
    double potentialTemperatureKelvin = 0.0;
    double meltFraction = 0.0;
    chemistry::ElementMasses elements{};
    double peakConvectiveFluxWattsPerSquareMeter = 0.0;
    double upperLayerBuoyancyMetersPerSecondSquared = 0.0;
    double peakSpeedMetersPerSecond = 0.0;
};

} // namespace derivean::simulation::magma
