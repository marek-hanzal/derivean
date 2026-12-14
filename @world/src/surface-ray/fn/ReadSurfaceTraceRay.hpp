#pragma once
#include "spatial-index/fn/SpatialIndex.hpp"
#include "surface-ray/schema/SurfaceTraceRayReading.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <expected>
#include <string>

namespace derivean::world {
// Read the one-sided state at each exact S01 vacuum/occupied crossing.
[[nodiscard]] std::expected<SurfaceTraceRayReading, std::string> readSurfaceTraceRay(const MatterView& view,
                                                                                     Vector3Double originMeters,
                                                                                     Vector3Double direction);
} // namespace derivean::world
