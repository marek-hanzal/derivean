#pragma once

#include "post-impact-cooling/constant/PostImpactThermalProperties.hpp"

#include <cmath>

namespace derivean::simulation::postImpact {

// Two compliant banks each use the silicate lateral diffusion length at the 1,000 Julian year checkpoint.
inline const double lidDeformationBankWidthMeters = std::sqrt(
    mantleConductivityWattsPerMeterKelvin * (1000.0 * 365.25 * 86400.0) /
    (mantleDensityKilogramsPerCubicMeter * mantleSpecificHeatJoulesPerKilogramKelvin));

} // namespace derivean::simulation::postImpact
