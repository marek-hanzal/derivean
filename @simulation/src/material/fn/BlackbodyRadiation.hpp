#pragma once

#include "material/type/LinearRgbColor.hpp"

namespace derivean::simulation::material {

// Integrates Planck's spectral radiance law (Planck 1901) against CIE 1931 color matching
// approximations (Wyman, Sloan & Shirley 2013) to produce physical linear sRGB chromaticity
// scaled by relative thermal emission luminance.
LinearRgbColor computeBlackbodyLinearRgb(double temperatureKelvin) noexcept;

} // namespace derivean::simulation::material
