#include "camera/fn/CameraOperations.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "live-surface-time/fn/GeologicalEpochTransition.hpp"
#include "planet-run/fn/EvaluateSurfaceLandingAvailability.hpp"
#include "planet/service/PlanetControl.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "surface-session/fn/ResolveSurfaceLocalClock.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <memory>
#include <numbers>
#include <utility>

namespace derivean::application {
namespace {

using namespace engine::surfaceExplorer;

} // namespace

PlanetControl::~PlanetControl() = default;

engine::planetRun::SurfaceLandingAvailability PlanetControl::surfaceLandingAvailability() const {
    return engine::planetRun::evaluateSurfaceLandingAvailability(read());
}

bool PlanetControl::isSurfaceLandingUnlocked() const {
    return surfaceLandingAvailability().unlocked;
}

void PlanetControl::resetSurfaceState() {
    cancelPendingSurfaceTimeTransition();
    cancelAsynchronousSurfaceFlowCatchUp();
    surfaceSession_.surface = {};
    if (surfaceSession_.surfaceCollision) {
        surfaceSession_.surfaceCollision->invalidateTerrain();
    }
    surfaceFlow_.store.reset();
    liveHazards_.liveBolideSystem.reset();
    liveHazards_.liveSeismicSystem.reset();
    liveHazards_.stratifiedDaytimeSession.reset();
    surfaceSession_.renderStatistics = {};
    surfaceFlow_.lastStepMilliseconds = 0.0;
    surfaceSession_.lastSurfaceCollisionMilliseconds = 0.0;
    surfaceSession_.lastHorizontalSpeedMetersPerSecond = 0.0;
    surfaceSession_.hasHorizontalMotionTimestamp = false;
    surfaceSession_.pendingInitialVolumetricSettle = false;
    surfaceSession_.hasSynchronizedSurfaceState = false;
    ++surfaceSession_.surfaceLandingGeneration;
    surfaceSession_.surface.surfaceLandingGeneration = surfaceSession_.surfaceLandingGeneration;
    ++surfaceSession_.surfaceRevision;
}

PlanetControl::Result PlanetControl::enterLocalSurface(std::optional<core::Vector3Double> targetDirection,
                                                       bool startFlying, double startAltitudeMeters,
                                                       std::optional<double> yawRadians,
                                                       std::optional<double> pitchRadians,
                                                       std::optional<double> requestedLocalElapsedSeconds) {
    const auto status = read();
    const auto landingAvailability = engine::planetRun::evaluateSurfaceLandingAvailability(status);
    if (!landingAvailability.unlocked) {
        return std::unexpected(engine::planetRun::formatSurfaceLandingLockedMessage(landingAvailability));
    }
    if (!std::isfinite(startAltitudeMeters) || startAltitudeMeters < 0.0) {
        return std::unexpected("Surface altitude must be finite and nonnegative.");
    }

    const auto& snapshot = *status.snapshot;
    const double radiusMeters = snapshot.reference.meanSurfaceRadiusMeters;
    glm::dvec3 landingDirection{0.0, 0.0, 1.0};
    if (targetDirection) {
        const double length = core::computeVectorLength(*targetDirection);
        if (!std::isfinite(length) || length <= 0.0) {
            return std::unexpected("Landing direction must be a nonzero finite vector.");
        }
        landingDirection = glm::normalize(
            glm::dvec3{targetDirection->coordinateX, targetDirection->coordinateY, targetDirection->coordinateZ});
    } else if (viewport_.view.selection) {
        const auto& unit = viewport_.view.selection->surfaceDirectionUnit;
        landingDirection = glm::normalize(glm::dvec3{unit.coordinateX, unit.coordinateY, unit.coordinateZ});
    } else {
        const auto cameraPosition =
            engine::camera::computeActiveCameraPosition(engine::planetView::toCameraState(viewport_.view));
        landingDirection = glm::normalize(glm::dvec3(cameraPosition));
    }

    auto& surface = surfaceSession_.surface;
    auto relief = prepareSurfaceRelief(snapshot, surface.relief, ensureInteractiveWorkQueue());
    if (!relief) {
        return std::unexpected("Could not prepare Voronoi surface relief.");
    }
    if (!surfaceSession_.surfaceCollision) {
        surfaceSession_.surfaceCollision = std::make_unique<SurfacePlayerCollision>();
    } else {
        surfaceSession_.surfaceCollision->invalidateTerrain();
    }

    surface.active = true;
    surface.mapOverlayOpen = false;
    surface.flatMap = false;
    surface.dayNightTimeScalePreset = engine::liveSurfaceTime::defaultDayNightTimeScalePreset;
    surface.resumedDayNightTimeScalePreset = engine::liveSurfaceTime::defaultDayNightTimeScalePreset;
    surface.liveTimePlaying = true;
    surface.localElapsedSeconds = engine::surfaceSession::resolveSurfaceLocalElapsedSecondsForSnapshot(
        snapshot, surfaceFlow_.store.get(), liveHazards_.liveBolideSystem.get(), liveHazards_.liveSeismicSystem.get(),
        surface.localElapsedSeconds, requestedLocalElapsedSeconds);
    const auto nextSnapshotTimestamp =
        engine::liveSurfaceTime::makeLiveSurfaceTimestampFromExactSeconds(snapshot.sample->time.elapsedSeconds);
    const bool preserveFlowPhysicsClock =
        surfaceFlow_.store != nullptr && surfaceFlow_.store->sourceRunIdentity != 0U &&
        surfaceFlow_.store->sourceRunIdentity == snapshot.runIdentity && surfaceFlow_.store->hasEpochClock &&
        !engine::liveSurfaceTime::isGeologicalEpochJump(
            true, true, surfaceFlow_.store->lastEpochTimestamp, nextSnapshotTimestamp, snapshot.sample->time.mode,
            surfaceFlow_.store->sourceMatterRevision != snapshot.revision());
    surface.localSurfacePhysicsElapsedSeconds =
        preserveFlowPhysicsClock ? std::max(0.0, surfaceFlow_.store->sessionElapsedSeconds) : 0.0;
    surface.flashlightMode = render::world::SurfaceFlashlightMode::Off;
    if (relief && surfaceSession_.liveMesoElevationChannel &&
        relief->liveMesoElevation != surfaceSession_.liveMesoElevationChannel) {
        auto attachedRelief = std::make_shared<engine::surfaceExplorer::SurfaceRelief>(*relief);
        attachedRelief->liveMesoElevation = surfaceSession_.liveMesoElevationChannel;
        relief = std::move(attachedRelief);
    }
    surface.relief = std::move(relief);
    surface.explorer = placeSurfaceExplorer(landingDirection);
    if (yawRadians && std::isfinite(*yawRadians)) {
        surface.explorer.yawRadians = *yawRadians;
    }
    if (pitchRadians && std::isfinite(*pitchRadians)) {
        constexpr double pitchLimitRadians = 89.0 * std::numbers::pi / 180.0;
        surface.explorer.pitchRadians = std::clamp(*pitchRadians, -pitchLimitRadians, pitchLimitRadians);
    }
    const bool initialFlying = startFlying || startAltitudeMeters > 0.0;
    const double clampedStartAltitudeMeters = std::min(startAltitudeMeters, maximumSurfaceAltitudeMeters);
    surface.explorer.flying = initialFlying;
    surface.explorer.altitudeMeters = clampedStartAltitudeMeters;
    refreshLocalSurfaceFlowPatch(snapshot, true);
    settleSurfaceLanding(surface.explorer, radiusMeters, *surface.relief);
    surface.explorer.flying = initialFlying;
    surface.explorer.altitudeMeters = clampedStartAltitudeMeters;
    surfaceSession_.pendingInitialVolumetricSettle = !initialFlying;
    ++surfaceSession_.surfaceLandingGeneration;
    surface.surfaceLandingGeneration = surfaceSession_.surfaceLandingGeneration;
    ++surfaceSession_.surfaceRevision;
    synchronizeSurfaceWithSnapshot(snapshot, false);
    refreshSurfaceSelection(snapshot);
    invalidatePreparedFrame();
    return {};
}

PlanetControl::Result PlanetControl::leaveLocalSurface() {
    cancelAsynchronousSurfaceFlowCatchUp();
    surfaceSession_.lastHorizontalSpeedMetersPerSecond = 0.0;
    surfaceSession_.hasHorizontalMotionTimestamp = false;
    surfaceSession_.pendingInitialVolumetricSettle = false;
    auto& surface = surfaceSession_.surface;
    if (!surface.active) {
        return {};
    }
    const auto status = read();
    if (status.snapshot) {
        const double radiusMeters = status.snapshot->reference.meanSurfaceRadiusMeters;
        const auto direction = surfaceExplorerDirection(surface.explorer, radiusMeters);
        const auto geographic =
            simulation::sphere::computeGeographicCoordinatesDegrees({direction.x, direction.y, direction.z});
        constexpr double radiansPerDegree = std::numbers::pi / 180.0;
        viewport_.view =
            engine::planetView::setViewSphericalAngles(viewport_.view, -geographic.longitudeDegrees * radiansPerDegree,
                                                       geographic.latitudeDegrees * radiansPerDegree);
        refreshSurfaceSelection(*status.snapshot);
    }
    viewport_.view.flatMap = false;
    surface.active = false;
    surface.mapOverlayOpen = false;
    surface.flatMap = false;
    surface.surfaceInspectorVisible = false;
    surface.surfaceInspectionReport.reset();
    ++surfaceSession_.surfaceRevision;
    invalidatePreparedFrame();
    return {};
}

PlanetControl::Result PlanetControl::setSurfaceMapOverlay(bool open) {
    auto& surface = surfaceSession_.surface;
    if (!surface.active) {
        return setFlatMap(open);
    }
    surface.mapOverlayOpen = open;
    if (open) {
        const auto status = read();
        if (status.snapshot) {
            const auto direction =
                surfaceExplorerDirection(surface.explorer, status.snapshot->reference.meanSurfaceRadiusMeters);
            const auto geographic =
                simulation::sphere::computeGeographicCoordinatesDegrees({direction.x, direction.y, direction.z});
            constexpr double radiansPerDegree = std::numbers::pi / 180.0;
            viewport_.view.flatCenterLongitudeRadians = geographic.longitudeDegrees * radiansPerDegree;
            viewport_.view.flatCenterLatitudeRadians = geographic.latitudeDegrees * radiansPerDegree;
            viewport_.view = engine::planetView::setViewSphericalAngles(viewport_.view,
                                                                        -geographic.longitudeDegrees * radiansPerDegree,
                                                                        geographic.latitudeDegrees * radiansPerDegree);
        }
        if (viewport_.view.flatMap) {
            viewport_.view = engine::planetView::clampFlatMapView(viewport_.view, currentViewportAspectRatio());
        }
        surface.flatMap = viewport_.view.flatMap;
        surface.surfaceInspectorVisible = false;
        surface.surfaceInspectionReport.reset();
    } else {
        surface.flatMap = false;
    }
    ++surfaceSession_.surfaceRevision;
    invalidatePreparedFrame();
    return {};
}

PlanetControl::Result PlanetControl::toggleSurfaceMapOverlay() {
    return setSurfaceMapOverlay(!surfaceSession_.surface.mapOverlayOpen);
}

PlanetControl::Result PlanetControl::setSurfaceFlatMap(bool enabled) {
    if (surfaceSession_.surface.active && enabled) {
        viewport_.view.flatMap = true;
    }
    return setSurfaceMapOverlay(enabled);
}

PlanetControl::Result PlanetControl::toggleSurfaceFlatMap() {
    return toggleSurfaceMapOverlay();
}

} // namespace derivean::application
