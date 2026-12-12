#pragma once

namespace derivean::simulation::magma {

// Šrámek et al. (2013), table 3a. Adopt the bulk silicate Earth inventory
// before degassing or separating out any crust. Excludes core mass.
inline constexpr double bulkSilicateMassKilograms = 4.0301e24;

// Nikolaou et al. (2019), A1 and A4 evaluated at zero pressure.
inline constexpr double referenceSolidusKelvin = 1393.811;
inline constexpr double referenceLiquidusKelvin = 2014.497;

// Lebrun et al. (2013), table 1.
inline constexpr double specificHeatJoulesPerKilogramKelvin = 1000.0;
inline constexpr double latentHeatJoulesPerKilogram = 400000.0;

// Constant liquid heat capacity evaluated at the 3600 K calibration point.
// See MantleThermodynamics.hpp and docs/architecture.md, Mantle reference state.
inline constexpr double liquidHeatCapacityJoulesPerKilogramKelvin = 2070.0;
inline constexpr double liquidusEnthalpyJoulesPerKilogram =
    specificHeatJoulesPerKilogramKelvin * (referenceLiquidusKelvin - referenceSolidusKelvin) +
    latentHeatJoulesPerKilogram;

} // namespace derivean::simulation::magma
