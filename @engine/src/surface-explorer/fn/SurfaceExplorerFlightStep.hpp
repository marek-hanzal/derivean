#pragma once

#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <glm/vec2.hpp>

namespace derivean::engine::surfaceExplorer {

[[nodiscard]] double maximumReliefElevationMeters(const SurfaceRelief* relief) noexcept;

void synchronizeFlightElevationState(SurfaceExplorer& explorer, double feetElevationMeters,
                                     double maximumAltitudeMeters) noexcept;

[[nodiscard]] bool reanchorSurfaceExplorer(SurfaceExplorer& explorer, double radiusMeters,
                                           const SurfaceRelief* relief) noexcept;

// Advances one smooth exponentially damped 3D flight substep with an analytical ground-clearance floor
// (feet >= supportElevationMeters + flightMinimumGroundClearanceMeters) without invoking Jolt capsule collision.
void advanceSurfaceExplorerFlightSubstep(SurfaceExplorer& explorer, const SurfaceRelief* relief, double radiusMeters,
                                         double feetElevationMeters, double freeAirFloorElevationMeters,
                                         glm::dvec2 desiredHorizontalVelocityMetersPerSecond,
                                         double desiredVerticalVelocityMetersPerSecond, double maximumAltitudeMeters,
                                         double& remainingSecondsInOut) noexcept;

} // namespace derivean::engine::surfaceExplorer
