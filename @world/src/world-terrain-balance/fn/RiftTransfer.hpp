#pragma once

#include "world-terrain/schema/TerrainRift.hpp"

namespace derivean::world {

// Oriented minor arc between unit directions on a positive-radius sphere.
// The rift base lies within the flanks, which stop before the chart poles.
// Sum counterclockwise in the rift frame for the change of solid volume
// inside a stock polygon.
[[nodiscard]] double riftEdgeVolumeCubicMeters(const TerrainRift& rift, double radiusMeters, Vector3Double first,
                                               Vector3Double second) noexcept;

} // namespace derivean::world
