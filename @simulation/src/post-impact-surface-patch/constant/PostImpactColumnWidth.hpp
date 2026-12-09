#pragma once

#include "post-impact-cooling/constant/PostImpactThermalProperties.hpp"

#include <cmath>

namespace derivean::simulation::postImpact {

// Choose one lateral diffusion length at the existing thousand-year comparison checkpoint.
inline const double postImpactColumnWidthMeters = std::sqrt(
    mantleConductivityWattsPerMeterKelvin * (1000.0 * 365.25 * 86400.0) /
    (mantleDensityKilogramsPerCubicMeter * mantleSpecificHeatJoulesPerKilogramKelvin));

} // namespace derivean::simulation::postImpact
