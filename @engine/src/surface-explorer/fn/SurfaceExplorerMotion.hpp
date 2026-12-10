#pragma once

#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-explorer/schema/SurfaceExplorerView.hpp"
#include "surface-explorer/schema/SurfaceMotion.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

namespace derivean::engine::surfaceExplorer {

class SurfacePlayerCollision;

[[nodiscard]] SurfaceExplorerView readSurfaceExplorerView(const SurfaceExplorer& explorer, double radiusMeters,
                                                          const SurfaceRelief* relief = nullptr) noexcept;
[[nodiscard]] double readSurfaceExplorerGroundElevationMeters(const SurfaceExplorer& explorer, double radiusMeters,
                                                              const SurfaceRelief* relief) noexcept;
[[nodiscard]] glm::dvec3 surfaceDirectionToWorld(const SurfaceExplorer& explorer, glm::dvec3 direction) noexcept;
void turnSurfaceExplorer(SurfaceExplorer& explorer, double yawRadians, double pitchRadians) noexcept;
void toggleSurfaceFlight(SurfaceExplorer& explorer) noexcept;
void advanceSurfaceExplorer(SurfacePlayerCollision& collision, SurfaceExplorer& explorer, SurfaceMotion motion,
                            double radiusMeters, double surfaceGravityMetersPerSecondSquared,
                            double maximumAltitudeMeters, double seconds, const SurfaceRelief* relief = nullptr);

} // namespace derivean::engine::surfaceExplorer
