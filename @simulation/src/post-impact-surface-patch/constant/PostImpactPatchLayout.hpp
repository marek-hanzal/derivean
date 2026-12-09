#pragma once

#include <cstddef>

namespace derivean::simulation::postImpact {

inline constexpr int postImpactPatchColumnsPerSide = 3;
inline constexpr std::size_t postImpactPatchColumnCount = postImpactPatchColumnsPerSide * postImpactPatchColumnsPerSide;
inline constexpr std::size_t postImpactPatchCenterIndex = postImpactPatchColumnCount / 2;
inline constexpr std::size_t postImpactPatchSideIndex = postImpactPatchColumnsPerSide / 2;
inline constexpr std::size_t postImpactPatchCornerIndex = 0;

} // namespace derivean::simulation::postImpact
