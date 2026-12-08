#pragma once

#include "material-enthalpy/schema/MaterialEnthalpyProperties.hpp"

namespace derivean::simulation::materialEnthalpy {

// Desai (1986), Table 2, at ambient pressure. Solid heat capacity is the
// secant of tabulated enthalpy from 1350 K to the solid side of melting.
inline constexpr double ironMolarMassKilogramsPerMole = 0.055845; // NIST Chemistry WebBook.
inline constexpr double pureIronMeltingTemperatureKelvin = 1811.0;
inline constexpr MaterialEnthalpyProperties referencePureIronEnthalpy{
    .solidSpecificHeatJoulesPerKilogramKelvin =
        (58'831.0 - 40'176.0) / ((pureIronMeltingTemperatureKelvin - 1350.0) * ironMolarMassKilogramsPerMole),
    .liquidSpecificHeatJoulesPerKilogramKelvin = 46.632 / ironMolarMassKilogramsPerMole,
    .fusion = {
        .solidusKelvin = pureIronMeltingTemperatureKelvin,
        .liquidusKelvin = pureIronMeltingTemperatureKelvin,
        .fusionEnthalpyJoulesPerKilogram = 13'810.0 / ironMolarMassKilogramsPerMole,
    },
};

} // namespace derivean::simulation::materialEnthalpy
