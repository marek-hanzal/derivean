#pragma once

namespace derivean::simulation::magma {

// Šrámek et al. (2013), table 3a. Adopt the bulk silicate Earth inventory
// before separating out any crust. No core mass enters this reservoir.
inline constexpr double bulkSilicateMassKilograms = 4.0301e24;

// CHILI §4.4.1 (GOOEY) motivates the scale. The mean potential temperature
// and amplitude are scenario inputs, not measurements of the young Earth.
inline constexpr double initialMeanPotentialTemperatureKelvin = 3600.0;
inline constexpr double initialDipoleAmplitudeKelvin = 220.0;

// Nikolaou et al. (2019), A1 and A4 evaluated at zero pressure.
inline constexpr double referenceSolidusKelvin = 1393.811;
inline constexpr double referenceLiquidusKelvin = 2014.497;

// Lebrun et al. (2013), table 1.
inline constexpr double specificHeatJoulesPerKilogramKelvin = 1000.0;
inline constexpr double latentHeatJoulesPerKilogram = 400000.0;

} // namespace derivean::simulation::magma
