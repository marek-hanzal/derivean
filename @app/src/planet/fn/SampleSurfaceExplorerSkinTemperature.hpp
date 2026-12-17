#pragma once

#include "planet/schema/PlanetSurfaceFrame.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"

#include <cmath>
#include <cstdint>

namespace derivean::application {

// Refreshes the authoritative ground elevation and outer radiating skin temperature
// (L_surface plus active local flow) directly beneath the 3D surface explorer.
inline void refreshSurfaceGroundReadings(PlanetSurfaceFrame& surface, double radiusMeters) noexcept {
    if (!surface.relief) {
        surface.groundElevationMeters = 0.0;
        surface.surfaceSkinTemperatureKelvin = 0.0;
        return;
    }
    std::uint32_t triangleHint = engine::surfaceExplorer::invalidDelaunayTriangleHint;
    const bool highSpeedFlight =
        surface.explorer.flying && std::hypot(surface.explorer.lastObservedFlightVelocityMetersPerSecond.x,
                                              surface.explorer.lastObservedFlightVelocityMetersPerSecond.y) > 150.0;
    const engine::regionalCrustCascade::RegionalCascadeSamplingOptions cascadeOptions{
        .anchorDistanceMeters = 0.0,
        .forceAuthoritativeStageB = !highSpeedFlight,
        .allowNonBlockingVisualFallback = highSpeedFlight,
    };
    const auto surfaceSample = engine::surfaceExplorer::sampleSurfaceReliefWithHint(
        *surface.relief, engine::surfaceExplorer::surfaceGroundDirection(surface.explorer, radiusMeters), triangleHint,
        nullptr, &cascadeOptions);
    surface.groundElevationMeters =
        (surface.explorer.insideSurfaceGap && engine::surfaceExplorer::hasSurfaceGap(surfaceSample.column))
            ? (surfaceSample.column.floorLayer * engine::surfaceExplorer::surfaceVoxelHeightMeters)
            : engine::surfaceExplorer::surfaceVoxelColumnElevationMeters(surfaceSample.column);
    surface.surfaceSkinTemperatureKelvin =
        (std::isfinite(surfaceSample.surfaceTemperatureKelvin) && surfaceSample.surfaceTemperatureKelvin > 0.0f)
            ? static_cast<double>(surfaceSample.surfaceTemperatureKelvin)
            : 0.0;
}

} // namespace derivean::application
