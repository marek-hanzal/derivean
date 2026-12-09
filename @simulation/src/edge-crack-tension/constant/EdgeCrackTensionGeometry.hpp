#pragma once

#include <array>

namespace derivean::simulation::edgeCrackTension {

// Single-edge notch under uniform remote tension, Shi (2023), Table 3.2. See docs/credits.md.
inline constexpr std::array tensileGeometryCoefficients{1.122, -0.231, 10.550, -21.710, 30.382};
inline constexpr double maximumCalibratedCrackDepthFraction = 0.6;

} // namespace derivean::simulation::edgeCrackTension
