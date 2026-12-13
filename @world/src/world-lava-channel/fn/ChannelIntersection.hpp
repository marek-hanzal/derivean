#pragma once

#include "world-terrain/schema/TerrainRift.hpp"

#include <array>

namespace derivean::world {

// Solid lava inside a counterclockwise spherical cell, in equivalent metres
// over the reference sphere. Both narrowing ends are outside the channel.
[[nodiscard]] double channelIntersectionCubicMeters(const TerrainRift& rift, double radiusMeters,
                                                    const std::array<Vector3Double, 4>& corners) noexcept;

} // namespace derivean::world
