#pragma once
#include "voxel-material/schema/AppearanceExposure.hpp"
#include <span>

namespace derivean::render {
// Exposures are nonempty and ordered by increasing temperature, then liquid volume fraction.
[[nodiscard]] VoxelMaterialSource dominantAppearance(std::span<const AppearanceExposure> exposures);
} // namespace derivean::render
