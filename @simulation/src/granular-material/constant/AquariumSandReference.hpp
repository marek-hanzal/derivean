#pragma once

#include "granular-material/schema/GranularMaterial.hpp"

#include <numbers>
#include <numeric>

namespace derivean::simulation::granularMaterial {

// Sauret et al. (2014), Table 1: the mean start and stop angles of the aquarium sand in a slow rotating drum.
inline constexpr double aquariumSandStartAngleDegrees = 37.9;
inline constexpr double aquariumSandStopAngleDegrees = 33.7;
inline constexpr double aquariumSandMeanGrainDiameterMeters = 0.0009;

// The fixed-density closure takes the midpoint of the reported bulk-density range.
inline constexpr GranularMaterial referenceAquariumSand{
    std::midpoint(1500.0, 1670.0),
    aquariumSandStartAngleDegrees * (std::numbers::pi / 180.0),
    aquariumSandStopAngleDegrees * (std::numbers::pi / 180.0),
};

} // namespace derivean::simulation::granularMaterial
