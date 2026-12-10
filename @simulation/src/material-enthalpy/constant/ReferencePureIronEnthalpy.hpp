#pragma once

#include "material-enthalpy/schema/MaterialEnthalpyProperties.hpp"

#include <array>

namespace derivean::simulation::materialEnthalpy {

// Desai (1986), Tables 1–2 and Section 2.2, at ambient pressure.
inline constexpr double ironMolarMassKilogramsPerMole = 0.055845; // NIST Chemistry WebBook.
inline constexpr double pureIronMeltingTemperatureKelvin = 1811.0;
inline constexpr double ironWarmSolidBandBoundaryKelvin = 1350.0;
inline constexpr double ironColdSolidBandBoundaryKelvin = 800.0;
inline constexpr double ironMolarEnthalpyAt298KelvinJoules = 4'481.0;   // Relative to 0 K at 298.15 K, Section 2.2.
inline constexpr double ironMolarEnthalpyAt800KelvinJoules = 15'559.0;  // Relative to 298.15 K, Table 2.
inline constexpr double ironMolarEnthalpyAt1350KelvinJoules = 40'176.0; // Same reference.
inline constexpr std::array referenceIronLowerSolidHeatCapacityBands{
    SolidHeatCapacityBand{ironColdSolidBandBoundaryKelvin,
                          (ironMolarEnthalpyAt298KelvinJoules + ironMolarEnthalpyAt800KelvinJoules) /
                              (ironColdSolidBandBoundaryKelvin * ironMolarMassKilogramsPerMole)},
    SolidHeatCapacityBand{
        ironWarmSolidBandBoundaryKelvin,
        (ironMolarEnthalpyAt1350KelvinJoules - ironMolarEnthalpyAt800KelvinJoules) /
            ((ironWarmSolidBandBoundaryKelvin - ironColdSolidBandBoundaryKelvin) * ironMolarMassKilogramsPerMole)},
};
inline constexpr MaterialEnthalpyProperties referencePureIronEnthalpy{
    .solidSpecificHeatJoulesPerKilogramKelvin =
        (58'831.0 - ironMolarEnthalpyAt1350KelvinJoules) /
        ((pureIronMeltingTemperatureKelvin - ironWarmSolidBandBoundaryKelvin) * ironMolarMassKilogramsPerMole),
    .liquidSpecificHeatJoulesPerKilogramKelvin = 46.632 / ironMolarMassKilogramsPerMole,
    .fusion =
        {
            .solidusKelvin = pureIronMeltingTemperatureKelvin,
            .liquidusKelvin = pureIronMeltingTemperatureKelvin,
            .fusionEnthalpyJoulesPerKilogram = 13'810.0 / ironMolarMassKilogramsPerMole,
        },
    .lowerSolidHeatCapacityBands = referenceIronLowerSolidHeatCapacityBands,
};

} // namespace derivean::simulation::materialEnthalpy
