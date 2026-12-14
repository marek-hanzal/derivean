#pragma once
#include "surface-height/schema/SurfaceCrossing.hpp"
#include <span>

namespace derivean::application {
[[nodiscard]] const world::SurfaceCrossing* findLocalTerrainCrossing(std::span<const world::SurfaceCrossing> crossings,
                                                                     world::Vector3Double voxelCornerMeters,
                                                                     double maximumDistanceMeters);
} // namespace derivean::application
