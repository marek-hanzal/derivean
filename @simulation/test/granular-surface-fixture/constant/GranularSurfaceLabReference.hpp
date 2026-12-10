#pragma once

#include "granular-slope/schema/GranularSlopeGeometry.hpp"
#include "gravity/constant/StandardGravity.hpp"

#include <cstddef>
#include <numbers>

namespace derivean::simulation::granularSurfaceLab {

inline constexpr int granularLabRadiusInCells = 2;
// Sauret et al. (2014): use the 138 mm drum bore as the span across five cell footprints.
inline constexpr double granularLabPitchMeters = 0.138 / (2 * granularLabRadiusInCells + 1);
inline constexpr double granularLabInventoryKilograms = 0.250;
inline constexpr granularSlope::GranularSlopeGeometry granularLabGeometry{
    (std::numbers::sqrt3 / 2.0) * granularLabPitchMeters * granularLabPitchMeters,
    granularLabPitchMeters,
    gravity::standardGravityMetersPerSecondSquared,
};
inline constexpr std::size_t granularLabStepBudget = 256;

} // namespace derivean::simulation::granularSurfaceLab
