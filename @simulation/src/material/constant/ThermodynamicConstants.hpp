#pragma once

namespace derivean::simulation::material {

// Exact SI 2019 / CODATA 2018 Stefan-Boltzmann constant sigma [W / (m^2 * K^4)] (Stefan 1879; Boltzmann 1884).
inline constexpr double stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth = 5.670374419e-8;

// Cosmic Microwave Background equilibrium temperature of deep space [K] (Fixsen 2009).
inline constexpr double cosmicMicrowaveBackgroundTemperatureKelvin = 2.7255;

} // namespace derivean::simulation::material
