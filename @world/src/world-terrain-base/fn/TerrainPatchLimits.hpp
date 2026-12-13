#pragma once

#include "world-terrain-base/schema/TerrainPatch.hpp"

#include <algorithm>

namespace derivean::world {

// Bilinear interpolation is convex and the interior bubble lies in [0,1].
[[nodiscard]] inline std::ranges::minmax_result<double> terrainPatchLimits(const TerrainPatch& patch) noexcept {
    const auto [lower, upper] = std::ranges::minmax(patch.cornerThicknessMeters);
    return {lower + std::min(0., patch.correctionMeters), upper + std::max(0., patch.correctionMeters)};
}

} // namespace derivean::world
