#pragma once

#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-explorer/schema/SurfaceExplorerView.hpp"
#include "surface-explorer/schema/SurfaceMotion.hpp"

namespace derivean::engine::surfaceExplorer {

[[nodiscard]] SurfaceExplorerView readSurfaceExplorerView(const SurfaceExplorer& explorer, double radiusMeters) noexcept;
[[nodiscard]] glm::dvec3 surfaceDirectionToWorld(const SurfaceExplorer& explorer, glm::dvec3 direction) noexcept;
void turnSurfaceExplorer(SurfaceExplorer& explorer, double yawRadians, double pitchRadians) noexcept;
void toggleSurfaceFlight(SurfaceExplorer& explorer) noexcept;
void advanceSurfaceExplorer(SurfaceExplorer& explorer, SurfaceMotion motion, double radiusMeters,
    double surfaceGravityMetersPerSecondSquared, double maximumAltitudeMeters, double seconds) noexcept;

} // namespace derivean::engine::surfaceExplorer
