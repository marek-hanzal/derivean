#pragma once

#include "chemistry/schema/ElementMasses.hpp"

namespace derivean::simulation::magma {

// Mass includes dissolved elements. Temperature and melt fraction are
// diagnostics of the reference-pressure enthalpy.
struct MagmaOceanCell {
    double silicateMassKilograms = 0.0;
    double enthalpyJoules = 0.0;
    double potentialTemperatureKelvin = 0.0;
    double meltFraction = 0.0;
    chemistry::ElementMasses elements{};
    double upperLayerBuoyancyMetersPerSecondSquared = 0.0;
};

} // namespace derivean::simulation::magma
