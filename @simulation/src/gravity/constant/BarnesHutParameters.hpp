#pragma once
#include <cstddef>

namespace derivean::simulation::gravity {
// Hierarchical monopole octree parameters following Barnes & Hut (1986). See docs/credits.md.
// Direct pairwise summation preserves exact antisymmetry for small volume counts.
inline constexpr std::size_t directSummationVolumeLimit = 256;
inline constexpr std::size_t barnesHutLeafCapacity = 8;
inline constexpr unsigned barnesHutMaximumDepth = 32;
// Monopole opening angle: accept an internal node when bounding diameter / distance < opening angle.
inline constexpr double barnesHutOpeningAngle = 0.5;
} // namespace derivean::simulation::gravity
