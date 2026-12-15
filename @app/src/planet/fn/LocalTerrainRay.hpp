#pragma once
#include "planet/schema/LocalTerrainRayReading.hpp"
#include "voxel-view/schema/Ray.hpp"

namespace derivean::application {
struct LocalTerrainFrame;

[[nodiscard]] bool hasFlightImage(const LocalTerrainFrame& local);

[[nodiscard]] LocalTerrainRayReading readLocalTerrainRay(const LocalTerrainFrame& frame,
                                                         const engine::voxelView::Ray& ray);
} // namespace derivean::application
