#pragma once

namespace derivean::simulation::material {

// Stefan–Boltzmann constant rounded to ten significant digits (NIST CODATA 2018/2022, docs/credits.md).
inline constexpr double stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth = 5.670374419e-8;

// Exact 2019 SI / CODATA universal molar gas constant R [J / (mol * K)] (docs/credits.md).
inline constexpr double universalGasConstantJoulesPerMoleKelvin = 8.31446261815324;

// Cosmic microwave background radiation temperature (Fixsen 2009, ApJ 707, 916-920; docs/credits.md).
inline constexpr double cosmicMicrowaveBackgroundTemperatureKelvin = 2.72548;

} // namespace derivean::simulation::material
