#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/fn/SurfaceExplorerSmoothing.hpp"
#include "surface-player-collision/constant/SurfacePlayerCollisionSettings.hpp"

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

    const double preservedFeetMeters =
        previousFeetElevationMeters < afterGroundMeters ? afterGroundMeters : previousFeetElevationMeters;
    if (preservedFeetMeters > afterGroundMeters + surfacePlayerContactToleranceMeters) {
        explorer.grounded = false;
    }
    explorer.altitudeMeters = preservedFeetMeters - afterGroundMeters;
    explorer.insideSurfaceGap = false;
    clampSurfaceExplorerVisualOffsets(explorer, radiusMeters, &relief);
}

} // namespace derivean::engine::surfaceExplorer
