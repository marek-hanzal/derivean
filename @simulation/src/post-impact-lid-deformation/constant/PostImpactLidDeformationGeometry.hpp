#pragma once

#include "post-impact-surface-patch/constant/PostImpactColumnWidth.hpp"

namespace derivean::simulation::postImpact {

// Two compliant banks each use the existing lateral diffusion length as their gauge.
inline const double lidDeformationBankWidthMeters = postImpactColumnWidthMeters;

} // namespace derivean::simulation::postImpact
