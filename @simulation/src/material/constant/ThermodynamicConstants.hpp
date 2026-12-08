#pragma once

namespace derivean::simulation::material {

// Exact SI 2019 / CODATA 2018 Stefan-Boltzmann constant sigma [W / (m^2 * K^4)] (Stefan 1879; Boltzmann 1884; Tiesinga et al. 2021).
inline constexpr double stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth = 5.670374419e-8;

// Exact SI 2019 / CODATA 2018 universal molar gas constant R* [J / (mol * K)] (Tiesinga et al. 2021).
inline constexpr double universalGasConstantJoulesPerMoleKelvin = 8.31446261815324;

// Cosmic Microwave Background equilibrium temperature of deep space [K] (Fixsen 2009).
inline constexpr double cosmicMicrowaveBackgroundTemperatureKelvin = 2.7255;

} // namespace derivean::simulation::material
