#pragma once

#include "material/schema/LinearRgbColor.hpp"

namespace derivean::simulation::material {

// Integrates Planck's spectral radiance law (Planck 1901) against CIE 1931 color matching
// approximations (Wyman, Sloan & Shirley 2013) to produce physical linear sRGB chromaticity
// scaled by relative thermal emission luminance.
LinearRgbColor computeBlackbodyLinearRgb(double temperatureKelvin) noexcept;

// Stefan-Boltzmann outgoing net radiative heat flux [W/m^2] from a surface at temperatureKelvin
// into deep space at spaceTemperatureKelvin (Stefan 1879; Boltzmann 1884).
// Negative flux means the radiative background heats the surface.
double computeRadiativeHeatFluxWattsPerSquareMeter(double thermalEmissivity, double temperatureKelvin,
                                                   double spaceTemperatureKelvin) noexcept;

} // namespace derivean::simulation::material
