#pragma once
#include <limits>

namespace derivean::render {
inline constexpr double relativeAppearanceAreaRoundoff = 32 * std::numeric_limits<double>::epsilon();
inline constexpr double appearanceInputResolution = std::numeric_limits<float>::epsilon();
} // namespace derivean::render
