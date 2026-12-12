#pragma once

namespace derivean::simulation::chemistry {

// Molar gas constant from the SI defining constants (BIPM, 2019, table 1).
inline constexpr double gasConstantJoulesPerMoleKelvin = 8.31446261815324;

// Thermochemical reference for formation from the elements in their standard states.
// These are the conditions of the tabulated enthalpies, independent of the planet.
inline constexpr double referenceTemperatureKelvin = 298.15;
inline constexpr double referencePressurePascals = 100000.;

} // namespace derivean::simulation::chemistry
