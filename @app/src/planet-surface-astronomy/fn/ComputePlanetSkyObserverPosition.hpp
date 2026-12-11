#pragma once

#include "math/schema/Vector3Double.hpp"

namespace derivean::engine::surfaceExplorer {
struct SurfaceExplorer;
struct SurfaceRelief;
} // namespace derivean::engine::surfaceExplorer

namespace derivean::application {

struct SurfaceNavigation;

[[nodiscard]] simulation::math::Vector3Double computePlanetSkyObserverPosition(
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceRelief& relief,
    const SurfaceNavigation& navigation, double radiusMeters) noexcept;

} // namespace derivean::application
