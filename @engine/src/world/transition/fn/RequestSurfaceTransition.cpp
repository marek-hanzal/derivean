#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/type/SimulationWorldState.hpp"
#include "math/type/Vector3Double.hpp"

#include "math/fn/Vector3DoubleOperations.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"
#include "world/time/fn/CancelOrbitalTimeWarp.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::world {

void landAtPlanetDirection(
    SimulationWorldState& worldState,
    const simulation::math::Vector3Double& unitDirection
) {
    const simulation::math::Vector3Double normalizedTarget = simulation::math::normalizeVector(unitDirection);
    const voxel::SurfaceAnchor previousAnchor =
        worldState.pendingSurfaceTransition.pendingRegionSwitch
            ? worldState.pendingSurfaceTransition.previousAnchor
            : worldState.surfaceAnchor;
    const double cosineAngle = std::clamp(
        simulation::math::computeDotProduct(previousAnchor.anchorDirection, normalizedTarget),
        -1.0,
        1.0
    );
    const double greatCircleMeters =
        std::acos(cosineAngle) * worldState.planetConfiguration.planetRadiusMeters;

    // A same-site request targets the existing anchor. GPU preparation decides whether its
    // surface can be reused and only commits the camera after measuring support at its origin.
    if (greatCircleMeters < 1.0 && !worldState.pendingSurfaceTransition.pendingRegionSwitch) {
        if (worldState.activeSurfaceBufferMacroEpoch == worldState.orbitalMacroEpoch) {
            if (worldState.pendingSurfaceTransition.isReplayInProgress) {
                return;
            }
            // A live same-site landing may wait for a GPU shift. Clear prior warp work so the
            // orbit frame cannot invalidate the surface that this landing is going to reuse.
            cancelOrbitalTimeWarp(worldState);
        }
        worldState.pendingSurfaceTransition.previousAnchor = previousAnchor;
        worldState.pendingSurfaceTransition.targetAnchor = previousAnchor;
        worldState.pendingSurfaceTransition.isNearbyFootprintShift = false;
        worldState.pendingSurfaceTransition.nearbyDeltaEastMeters = 0.0;
        worldState.pendingSurfaceTransition.nearbyDeltaNorthMeters = 0.0;
        worldState.pendingSurfaceTransition.pendingRegionSwitch = true;
        return;
    }

    // Case 2: Any new planetary landing (nearby or distant) goes through the region transition manager so
    // the departing site's live fine detail is ALWAYS cached before shifting or switching, and any catch-up
    // replay is budgeted across frames before publishing SurfaceVoxels.
    // Keep worldState.surfaceAnchor, surfaceAnchorGeneration, and cameraState untouched until
    // preparePendingSurfaceTransition confirms GPU upload/init/shift success (#111 P1).
    const simulation::math::Vector3Double tangentDisplacement = simulation::math::subtractVectors(
        normalizedTarget,
        simulation::math::scaleVector(previousAnchor.anchorDirection, cosineAngle)
    );
    const double tangentLength = simulation::math::computeVectorLength(tangentDisplacement);
    double deltaEastMeters = 0.0;
    double deltaNorthMeters = 0.0;
    if (tangentLength > 1.0e-12) {
        const simulation::math::Vector3Double unitGeodesicTangent =
            simulation::math::scaleVector(tangentDisplacement, 1.0 / tangentLength);
        deltaEastMeters =
            simulation::math::computeDotProduct(unitGeodesicTangent, previousAnchor.eastAxis) * greatCircleMeters;
        deltaNorthMeters =
            simulation::math::computeDotProduct(unitGeodesicTangent, previousAnchor.northAxis) * greatCircleMeters;
    }
    constexpr double liveShiftRadiusMeters = 12000.0;
    const bool isNearbyFootprintShift =
        greatCircleMeters < liveShiftRadiusMeters &&
        std::abs(deltaEastMeters) < liveShiftRadiusMeters &&
        std::abs(deltaNorthMeters) < liveShiftRadiusMeters;

    const voxel::SurfaceAnchor targetAnchor = isNearbyFootprintShift
        ? voxel::transportSurfaceAnchorToDirection(worldState.planetGrid, previousAnchor, normalizedTarget)
        : voxel::buildSurfaceAnchorAtDirection(worldState.planetGrid, normalizedTarget);
    if (!worldState.pendingSurfaceTransition.pendingRegionSwitch) {
        worldState.pendingSurfaceTransition.previousAnchor = previousAnchor;
    }
    worldState.pendingSurfaceTransition.targetAnchor = targetAnchor;
    worldState.pendingSurfaceTransition.isNearbyFootprintShift = isNearbyFootprintShift;
    worldState.pendingSurfaceTransition.nearbyDeltaEastMeters = isNearbyFootprintShift ? deltaEastMeters : 0.0;
    worldState.pendingSurfaceTransition.nearbyDeltaNorthMeters = isNearbyFootprintShift ? deltaNorthMeters : 0.0;
    worldState.pendingSurfaceTransition.pendingRegionSwitch = true;
}

void switchActiveViewMode(SimulationWorldState& worldState, camera::ViewMode targetViewMode) {
    if (targetViewMode != camera::ViewMode::OrbitalGlobe) {
        // Macro deep-time warp runs strictly in OrbitalGlobe view.
        cancelOrbitalTimeWarp(worldState);
    }
    if (targetViewMode == camera::ViewMode::SurfaceVoxels &&
        worldState.activeSurfaceBufferMacroEpoch != worldState.orbitalMacroEpoch) {
        // Keep OrbitalGlobe visible until preparePendingSurfaceTransition rebuilds the active surface buffer
        // from the evolved authoritative GPU planet (#87).
        if (!worldState.pendingSurfaceTransition.pendingRegionSwitch) {
            worldState.pendingSurfaceTransition.previousAnchor = worldState.surfaceAnchor;
            worldState.pendingSurfaceTransition.targetAnchor = worldState.surfaceAnchor;
            worldState.pendingSurfaceTransition.isNearbyFootprintShift = false;
            worldState.pendingSurfaceTransition.nearbyDeltaEastMeters = 0.0;
            worldState.pendingSurfaceTransition.nearbyDeltaNorthMeters = 0.0;
            worldState.pendingSurfaceTransition.pendingRegionSwitch = true;
        }
        return;
    }
    const auto& landing = worldState.pendingSurfaceTransition;
    if (targetViewMode == camera::ViewMode::SurfaceVoxels &&
        (landing.pendingRegionSwitch || landing.isReplayInProgress)) {
        // The landing commits the surface view after the replay and its authoritative foot probe.
        return;
    }
    if (targetViewMode == camera::ViewMode::SurfaceVoxels) {
        worldState.pendingSurfaceTransition.departingPlayerMapPose.reset();
    }
    worldState.activeViewMode = targetViewMode;
}

} // namespace derivean::engine::world
