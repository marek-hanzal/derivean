#pragma once

#include "planet/fn/BuildSurfacePlayerMarker.hpp"
#include "planet/fn/SurfaceFlowSessionOperations.hpp"
#include "planet/schema/PlanetSurfaceSessionState.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::application {

inline void applyRestoredSurfaceExplorerState(PlanetSurfaceSessionState& surfaceSession,
                                              const engine::surfaceExplorer::SurfaceExplorer& savedExplorer,
                                              const engine::planetRun::Snapshot& snapshot) {
    auto& surface = surfaceSession.surface;
    const double radiusMeters = snapshot.reference.meanSurfaceRadiusMeters;
    constexpr double pitchLimitRadians = 89.0 * std::numbers::pi / 180.0;
    surface.explorer.yawRadians = std::remainder(savedExplorer.yawRadians, 2.0 * std::numbers::pi);
    surface.explorer.pitchRadians = std::clamp(savedExplorer.pitchRadians, -pitchLimitRadians, pitchLimitRadians);
    surface.explorer.flying = savedExplorer.flying;
    surface.explorer.altitudeMeters =
        std::clamp(savedExplorer.altitudeMeters, 0.0, engine::surfaceExplorer::maximumSurfaceAltitudeMeters);
    surface.explorer.radialVelocityMetersPerSecond = savedExplorer.radialVelocityMetersPerSecond;
    surface.explorer.horizontalVelocityMetersPerSecond = savedExplorer.horizontalVelocityMetersPerSecond;
    surface.explorer.grounded = savedExplorer.grounded && !savedExplorer.flying;
    surface.explorer.insideSurfaceGap = savedExplorer.insideSurfaceGap;
    surface.explorer.hasAbsoluteFlightElevation = savedExplorer.flying && savedExplorer.hasAbsoluteFlightElevation;
    surface.explorer.absoluteFlightElevationMeters =
        surface.explorer.hasAbsoluteFlightElevation ? savedExplorer.absoluteFlightElevationMeters : 0.0;
    surface.explorer.synchronizedFlightAltitudeMeters =
        surface.explorer.hasAbsoluteFlightElevation ? savedExplorer.synchronizedFlightAltitudeMeters : 0.0;
    surface.explorer.terrainChartYawOffsetRadians = savedExplorer.terrainChartYawOffsetRadians;
    surfaceSession.pendingInitialVolumetricSettle = !surface.explorer.flying;
    applySurfaceExplorerGroundReadingsForSnapshot(surface, snapshot, snapshot.planetSeed);
    surface.playerMarker = buildSurfacePlayerMarker(surface.explorer, radiusMeters);
    surface.surfaceRevision = ++surfaceSession.surfaceRevision;
}

} // namespace derivean::application
