#pragma once

#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-explorer/schema/SurfaceExplorerView.hpp"
#include "surface-explorer/schema/SurfaceMotion.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::surfaceExplorer {

class SurfacePlayerCollision;

// Yaw relative to the local voxel axes. Steering input stays continuous across tangent chart shifts.
[[nodiscard]] double surfaceChartYawRadians(const SurfaceExplorer& explorer) noexcept;
[[nodiscard]] SurfaceExplorerView readSurfaceExplorerView(const SurfaceExplorer& explorer, double radiusMeters,
                                                          const SurfaceRelief* relief = nullptr) noexcept;
[[nodiscard]] glm::dvec3 surfaceGroundDirection(const SurfaceExplorer& explorer, double radiusMeters) noexcept;
void settleSurfaceLanding(SurfaceExplorer& explorer, double radiusMeters, const SurfaceRelief& relief) noexcept;
void reconcileSurfaceSupport(SurfaceExplorer& explorer, double radiusMeters, const SurfaceRelief& previous,
                             const SurfaceRelief& next, core::WorkQueue* workQueue = nullptr) noexcept;
[[nodiscard]] double readSurfaceExplorerFeetElevationMeters(const SurfaceExplorer& explorer, double radiusMeters,
                                                            const SurfaceRelief* relief) noexcept;
void reconcileSurfaceSupportAfterInPlaceReliefMutation(SurfaceExplorer& explorer, double radiusMeters,
                                                       const SurfaceRelief& relief,
                                                       double previousFeetElevationMeters) noexcept;
[[nodiscard]] double readSurfaceExplorerGroundElevationMeters(const SurfaceExplorer& explorer, double radiusMeters,
                                                              const SurfaceRelief* relief) noexcept;
[[nodiscard]] glm::dvec3 surfaceDirectionToWorld(const SurfaceExplorer& explorer, glm::dvec3 direction) noexcept;
void turnSurfaceExplorer(SurfaceExplorer& explorer, double yawRadians, double pitchRadians) noexcept;
void toggleSurfaceFlight(SurfaceExplorer& explorer) noexcept;
void advanceSurfaceExplorer(SurfacePlayerCollision& collision, SurfaceExplorer& explorer, SurfaceMotion motion,
                            double radiusMeters, double surfaceGravityMetersPerSecondSquared,
                            double maximumAltitudeMeters, double seconds, const SurfaceRelief* relief = nullptr,
                            core::WorkQueue* workQueue = nullptr);

} // namespace derivean::engine::surfaceExplorer
