#pragma once

#include "surface-explorer/schema/SurfaceExplorer.hpp"

#include <cmath>

namespace derivean::render::world {

inline constexpr double highSpeedSurfaceFlightThresholdMetersPerSecond = 150.0;

[[nodiscard]] inline bool isHighSpeedSurfaceFlight(const engine::surfaceExplorer::SurfaceExplorer& explorer) noexcept {
    return explorer.flying && std::hypot(explorer.lastObservedFlightVelocityMetersPerSecond.x,
                                         explorer.lastObservedFlightVelocityMetersPerSecond.y) >
                                  highSpeedSurfaceFlightThresholdMetersPerSecond;
}

} // namespace derivean::render::world
