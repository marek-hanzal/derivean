#pragma once

#include <numbers>

namespace derivean::application::ui {

// This slope makes the elevation change one half of the travel along the face.
inline constexpr double inclinedShearSlopeRadians = std::numbers::pi / 6.0;

// A sudden elastic release doubles the static load at most. The light mass stays below yield throughout.
inline constexpr double inclinedShearLightLoadFraction = 0.25;
inline constexpr double inclinedShearHeavyLoadFraction = 2.0;

} // namespace derivean::application::ui
