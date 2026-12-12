#pragma once

namespace derivean::simulation::magma {

// A column of bulk silicate. The last two values are diagnostics of the
// reference-pressure enthalpy, never independent reservoirs.
struct MagmaOceanCell {
    double silicateMassKilograms = 0.0;
    double enthalpyJoules = 0.0;
    double potentialTemperatureKelvin = 0.0;
    double meltFraction = 0.0;
};

} // namespace derivean::simulation::magma
