#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/EvaluateVolumetricSurfaceSupport.hpp"
#include "surface-explorer/fn/ResolveVolumetricWalkResumeEscape.hpp"
#include "surface-explorer/fn/SampleVolumetricAimColumn.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/fn/SurfaceExplorerSmoothing.hpp"
#include "surface-player-collision/constant/SurfacePlayerCollisionSettings.hpp"
#include "surface-volumetric-terrain/fn/VolumetricTerrainEligibility.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::engine::surfaceExplorer {

double readSurfaceExplorerFeetElevationMeters(const SurfaceExplorer& explorer, double radiusMeters,
                                              const SurfaceRelief* relief) noexcept {
    if (hasActiveAbsoluteFlightElevation(explorer)) {
        return explorer.absoluteFlightElevationMeters;
    }
    return readSurfaceExplorerGroundElevationMeters(explorer, radiusMeters, relief) + explorer.altitudeMeters;
}

void reconcileSurfaceSupportAfterInPlaceReliefMutation(SurfaceExplorer& explorer, double radiusMeters,
                                                       const SurfaceRelief& relief,
                                                       double previousFeetElevationMeters) noexcept {
    const double afterGroundMeters = readSurfaceExplorerGroundElevationMeters(explorer, radiusMeters, &relief);
    if (hasActiveAbsoluteFlightElevation(explorer)) {
        explorer.altitudeMeters = explorer.absoluteFlightElevationMeters - afterGroundMeters;
        explorer.synchronizedFlightAltitudeMeters = explorer.altitudeMeters;
        explorer.insideSurfaceGap = explorer.altitudeMeters < -surfacePlayerContactToleranceMeters;
        clampSurfaceExplorerVisualOffsets(explorer, radiusMeters, &relief);
        return;
    }

    double preservedFeetMeters = previousFeetElevationMeters;
    if (!explorer.flying && surfaceVolumetricTerrain::isVolumetricTerrainPlanetEligible(&relief) &&
        relief.planetaryCells) {
        std::uint32_t triangleHint = invalidDelaunayTriangleHint;
        const auto column = detail::sampleVolumetricColumnWithSlopeGradient(
            explorer, *relief.planetaryCells, radiusMeters, explorer.chartMeters, triangleHint, &relief);
        constexpr double lowerBodyProbeOffsetMeters = 0.10;
        const double playerHeightDoubleMeters = static_cast<double>(surfacePlayerHeightMeters);
        const double lowerBodyDistanceMeters = surfaceVolumetricTerrain::evaluateVolumetricTerrainSignedDistanceMeters(
            column, {explorer.chartMeters.x, preservedFeetMeters + lowerBodyProbeOffsetMeters, explorer.chartMeters.y});
        const double headDistanceMeters = surfaceVolumetricTerrain::evaluateVolumetricTerrainSignedDistanceMeters(
            column, {explorer.chartMeters.x, preservedFeetMeters + playerHeightDoubleMeters, explorer.chartMeters.y});
        const bool embeddedInSolid = (lowerBodyDistanceMeters <= 0.0) || (headDistanceMeters <= 0.0);

        if (embeddedInSolid) {
            const bool escapedFromSolid =
                detail::resolveVolumetricWalkResumeEscape(explorer, relief, radiusMeters, preservedFeetMeters);
            if (!escapedFromSolid && preservedFeetMeters < afterGroundMeters + 0.05) {
                preservedFeetMeters = afterGroundMeters + 0.05;
            }
            explorer.radialVelocityMetersPerSecond = std::max(0.0, explorer.radialVelocityMetersPerSecond);
            explorer.grounded = false;
        } else if (explorer.grounded) {
            const double supportProbeDistanceMeters =
                surfaceVolumetricTerrain::evaluateVolumetricTerrainSignedDistanceMeters(
                    column, {explorer.chartMeters.x, preservedFeetMeters - surfacePlayerContactToleranceMeters - 0.05,
                             explorer.chartMeters.y});
            if (preservedFeetMeters > afterGroundMeters + surfacePlayerContactToleranceMeters ||
                supportProbeDistanceMeters > 0.02) {
                explorer.grounded = false;
            }
        }
    }

    const double finalGroundMeters = readSurfaceExplorerGroundElevationMeters(explorer, radiusMeters, &relief);
    explorer.altitudeMeters = preservedFeetMeters - finalGroundMeters;
    explorer.insideSurfaceGap =
        preservedFeetMeters < finalGroundMeters - surfacePlayerContactToleranceMeters &&
        (!surfaceVolumetricTerrain::isVolumetricTerrainPlanetEligible(&relief) ||
         detail::hasOpenVolumetricCavityAtFeet(explorer, relief, radiusMeters, explorer.chartMeters,
                                               preservedFeetMeters, finalGroundMeters));
    clampSurfaceExplorerVisualOffsets(explorer, radiusMeters, &relief);
}

} // namespace derivean::engine::surfaceExplorer
