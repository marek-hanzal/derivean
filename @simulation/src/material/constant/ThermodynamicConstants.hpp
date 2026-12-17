#pragma once

namespace derivean::simulation::material {

// Stefan–Boltzmann constant rounded to ten significant digits (NIST CODATA 2018/2022, docs/credits.md).
inline constexpr double stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth = 5.670374419e-8;

// Exact 2019 SI / CODATA universal molar gas constant R [J / (mol * K)] (docs/credits.md).
inline constexpr double universalGasConstantJoulesPerMoleKelvin = 8.31446261815324;

} // namespace derivean::simulation::material
