#pragma once

#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <glm/vec2.hpp>
#include <optional>

namespace derivean::engine::surfaceExplorer {

[[nodiscard]] double maximumReliefElevationMeters(const SurfaceRelief* relief) noexcept;

// Computes an exact free-air flight substep when flying safely above local terrain (checked at midpoint and endpoint);
// returns empty when approaching within four meters of terrain so Jolt collision takes over seamlessly.
[[nodiscard]] std::optional<double> computeFreeAirFlightStepSeconds(
    const SurfaceExplorer& explorer, const SurfaceRelief* relief, double radiusMeters, double feetElevationMeters,
    double freeAirFloorElevationMeters, glm::dvec2 projectedVelocity, double totalVerticalVelocity,
    double remainingSeconds) noexcept;

void synchronizeFlightElevationState(SurfaceExplorer& explorer, double feetElevationMeters,
                                     double maximumAltitudeMeters) noexcept;

[[nodiscard]] bool reanchorSurfaceExplorer(SurfaceExplorer& explorer, double radiusMeters,
                                           const SurfaceRelief* relief) noexcept;

[[nodiscard]] bool tryAdvanceFreeAirFlightSubstep(SurfaceExplorer& explorer, const SurfaceRelief* relief,
                                                  double radiusMeters, double feetElevationMeters,
                                                  double freeAirFloorElevationMeters, glm::dvec2 projectedVelocity,
                                                  double totalVerticalVelocity, double maximumAltitudeMeters,
                                                  double& remainingSecondsInOut) noexcept;

} // namespace derivean::engine::surfaceExplorer
