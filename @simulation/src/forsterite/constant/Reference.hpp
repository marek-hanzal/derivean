#pragma once

namespace derivean::simulation::forsterite {
// SI per mole of bulk Mg₂SiO₄. See docs/forsterite.md for the common energy and entropy origins.
inline constexpr double molarMassKilograms = 0.1406931;
inline constexpr double periclaseMolarMassKilograms = 0.0403044;
inline constexpr double referenceTemperatureKelvin = 2163.;
inline constexpr double minimumTemperatureKelvin = 1000.;
inline constexpr double maximumTemperatureKelvin = 6000.;
inline constexpr double minimumPressurePascals = 10.4;
inline constexpr double maximumPressurePascals = 170.e9;
} // namespace derivean::simulation::forsterite
