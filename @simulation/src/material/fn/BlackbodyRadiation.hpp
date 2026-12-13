#pragma once

#include "material/schema/LinearRgbColor.hpp"

namespace derivean::simulation::material {

// Integrates Planck's spectral radiance law (Planck 1901) against CIE 1931 color matching
// approximations (Wyman, Sloan & Shirley 2013, equation 4 and table 1). The visible band
// spans 380 to 780 nm in 10 nm steps. This is display color, not a heat flux.
LinearRgbColor computeBlackbodyLinearRgb(double temperatureKelvin) noexcept;

} // namespace derivean::simulation::material
