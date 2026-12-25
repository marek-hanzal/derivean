#pragma once

#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

struct SurfaceExplorer;
struct SurfaceRelief;

void resetSurfaceExplorerVisualOffsets(SurfaceExplorer& explorer) noexcept;
void resetSurfaceExplorerMotionState(SurfaceExplorer& explorer) noexcept;
[[nodiscard]] bool hasActiveSurfaceExplorerTransition(const SurfaceExplorer& explorer) noexcept;

[[nodiscard]] glm::dvec2 updateSurfaceExplorerHorizontalVelocity(glm::dvec2 currentVelocityMetersPerSecond,
                                                                 glm::dvec2 desiredVelocityMetersPerSecond,
                                                                 bool grounded, double stepSeconds) noexcept;
[[nodiscard]] glm::dvec3 updateSurfaceExplorerFlightVelocity(glm::dvec3 currentVelocityMetersPerSecond,
                                                             glm::dvec3 desiredVelocityMetersPerSecond,
                                                             double stepSeconds) noexcept;
void rotateSurfaceExplorerHorizontalVelocity(const SurfaceExplorer& previous, SurfaceExplorer& candidate) noexcept;

[[nodiscard]] double computeLandingDipTargetDepthMeters(double impactSpeedMetersPerSecond) noexcept;
void clampSurfaceExplorerVisualOffsets(SurfaceExplorer& explorer, double radiusMeters,
                                       const SurfaceRelief* relief) noexcept;
[[nodiscard]] double computeClampedVisualEyeOffsetMeters(const SurfaceExplorer& explorer, double radiusMeters,
                                                         const SurfaceRelief* relief) noexcept;

void updateSurfaceExplorerVerticalFeel(SurfaceExplorer& explorer, double radiusMeters, const SurfaceRelief* relief,
                                       bool startedOnGround, bool endedOnGround, bool jumping, double stepDeltaMeters,
                                       double impactSpeedMetersPerSecond, double stepSeconds) noexcept;

} // namespace derivean::engine::surfaceExplorer
