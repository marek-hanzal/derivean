#pragma once

#include "post-impact-initial-state/constant/PostImpactReference.hpp"

namespace derivean::simulation::postImpact {

// Monteux, Andrault & Samuel (2016), Table 1. Apply the density contrast to the
// existing effective liquid mantle density so the year-zero shell masses and volumes agree.
inline constexpr double mantleSolidDensityKilogramsPerCubicMeter = mantleDensityKilogramsPerCubicMeter * (1.0 + 0.015);

} // namespace derivean::simulation::postImpact
