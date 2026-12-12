#pragma once

namespace derivean::simulation::chemistry {

// Thermochemical reference for formation from the elements in their standard states.
// These are the conditions of the tabulated enthalpies, independent of the planet.
inline constexpr double referenceTemperatureKelvin = 298.15;
inline constexpr double referencePressurePascals = 100000.;

} // namespace derivean::simulation::chemistry
