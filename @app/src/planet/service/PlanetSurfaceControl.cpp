#include "camera/fn/CameraOperations.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "live-surface-time/fn/GeologicalEpochTransition.hpp"
#include "planet/service/PlanetControl.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"
#include "surface-relief/fn/BuildAuthoritativeCrustalReliefData.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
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
    surfaceSession_.lastVisibleChunkCount = 0U;
    surfaceSession_.lastHeightfieldChunkCount = 0U;
    surfaceFlow_.lastStepMilliseconds = 0.0;
    surfaceSession_.lastSurfaceCollisionMilliseconds = 0.0;
    surfaceSession_.lastHorizontalSpeedMetersPerSecond = 0.0;
    surfaceSession_.hasHorizontalMotionTimestamp = false;
    ++surfaceSession_.surfaceLandingGeneration;
    surfaceSession_.surface.surfaceLandingGeneration = surfaceSession_.surfaceLandingGeneration;
    ++surfaceSession_.surfaceRevision;
}

PlanetControl::Result PlanetControl::enterLocalSurface(std::optional<core::Vector3Double> targetDirection,
                                                       bool startFlying, double startAltitudeMeters,
                                                       std::optional<double> yawRadians,
                                                       std::optional<double> pitchRadians) {
    const auto status = read();
    if (!status.snapshot || status.snapshot->columns() == nullptr) {
        return std::unexpected("No planet available to land on.");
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
    const auto warmedCrustalRelief = acquireAuthoritativeCrustalReliefData(snapshot, ensureInteractiveWorkQueue());
    static_cast<void>(warmedCrustalRelief);
    auto relief = prepareSurfaceRelief(snapshot, surface.relief);
    if (!relief) {
        return std::unexpected("Could not prepare Voronoi surface relief.");
    }
    if (!surfaceSession_.surfaceCollision) {
        surfaceSession_.surfaceCollision = std::make_unique<SurfacePlayerCollision>();
    } else {
        surfaceSession_.surfaceCollision->invalidateTerrain();
    }

    const std::uint64_t matterRevision = snapshot.revision();
    const auto nextSnapshotTimestamp =
        engine::liveSurfaceTime::makeLiveSurfaceTimestampFromExactSeconds(snapshot.sample->time.elapsedSeconds);
    const simulation::time::TimeMode nextTimeMode = snapshot.sample->time.mode;

    bool sameRunSession = false;
    bool matterRevisionChanged = true;
    bool hasPriorEpochSnapshot = false;
    engine::liveSurfaceTime::ExactLiveSurfaceTimestamp priorEpochSnapshotTimestamp{};
    bool hasPriorEffectiveTimestamp = false;
    engine::liveSurfaceTime::ExactLiveSurfaceTimestamp priorEffectiveTimestamp{};
    const auto trackPriorEffective = [&](const engine::liveSurfaceTime::ExactLiveSurfaceTimestamp& candidate) noexcept {
        if (!hasPriorEffectiveTimestamp ||
            engine::liveSurfaceTime::liveSurfaceTimestampDifferenceSeconds(candidate, priorEffectiveTimestamp) > 0.0) {
            priorEffectiveTimestamp = candidate;
            hasPriorEffectiveTimestamp = true;
        }
    };
    if (surfaceFlow_.store && surfaceFlow_.store->sourceRunIdentity == snapshot.runIdentity) {
        sameRunSession = true;
        matterRevisionChanged = surfaceFlow_.store->sourceMatterRevision != matterRevision;
        if (surfaceFlow_.store->hasEpochClock) {
            hasPriorEpochSnapshot = true;
            priorEpochSnapshotTimestamp = surfaceFlow_.store->lastEpochTimestamp;
            trackPriorEffective(engine::liveSurfaceTime::advanceLiveSurfaceTimestamp(
                surfaceFlow_.store->lastEpochTimestamp, std::max(0.0, surface.localElapsedSeconds)));
        }
    }
    if (liveHazards_.liveBolideSystem && liveHazards_.liveBolideSystem->initialized &&
        liveHazards_.liveBolideSystem->sourceRunIdentity == snapshot.runIdentity) {
        sameRunSession = true;
        matterRevisionChanged =
            matterRevisionChanged && (liveHazards_.liveBolideSystem->sourceMatterRevision != matterRevision);
        trackPriorEffective(liveHazards_.liveBolideSystem->currentTimestamp);
    }
    if (liveHazards_.liveSeismicSystem && liveHazards_.liveSeismicSystem->initialized &&
        liveHazards_.liveSeismicSystem->sourceRunIdentity == snapshot.runIdentity) {
        sameRunSession = true;
        matterRevisionChanged =
            matterRevisionChanged && (liveHazards_.liveSeismicSystem->sourceMatterRevision != matterRevision);
        trackPriorEffective(liveHazards_.liveSeismicSystem->currentTimestamp);
    }

    surface.active = true;
    surface.mapOverlayOpen = false;
    surface.flatMap = false;
    surface.liveTimePlaying = true;
    surface.localElapsedSeconds = engine::liveSurfaceTime::resolveReentryLocalElapsedSeconds(
        sameRunSession, hasPriorEpochSnapshot, priorEpochSnapshotTimestamp, hasPriorEffectiveTimestamp,
        priorEffectiveTimestamp, surface.localElapsedSeconds, nextSnapshotTimestamp, nextTimeMode,
        matterRevisionChanged);
    surface.flashlightMode = render::world::SurfaceFlashlightMode::Off;
    surface.relief = std::move(relief);
    surface.explorer = placeSurfaceExplorer(landingDirection);
    if (yawRadians && std::isfinite(*yawRadians)) {
        surface.explorer.yawRadians = *yawRadians;
    }
    if (pitchRadians && std::isfinite(*pitchRadians)) {
        constexpr double pitchLimitRadians = 89.0 * std::numbers::pi / 180.0;
        surface.explorer.pitchRadians = std::clamp(*pitchRadians, -pitchLimitRadians, pitchLimitRadians);
    }
    refreshLocalSurfaceFlowPatch(snapshot, true);
    settleSurfaceLanding(surface.explorer, radiusMeters, *surface.relief);
    surface.explorer.flying = startFlying || startAltitudeMeters > 0.0;
    surface.explorer.altitudeMeters = std::min(startAltitudeMeters, maximumSurfaceAltitudeMeters);
    surface.chunkStream = {};
    ++surfaceSession_.surfaceLandingGeneration;
    surface.surfaceLandingGeneration = surfaceSession_.surfaceLandingGeneration;
    ++surfaceSession_.surfaceRevision;
    synchronizeSurfaceWithSnapshot(snapshot);
    refreshSurfaceSelection(snapshot);
    presentation_.prepared.reset();
    return {};
}

PlanetControl::Result PlanetControl::leaveLocalSurface() {
    cancelAsynchronousSurfaceFlowCatchUp();
    surfaceSession_.lastHorizontalSpeedMetersPerSecond = 0.0;
    surfaceSession_.hasHorizontalMotionTimestamp = false;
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
    ++surfaceSession_.surfaceRevision;
    presentation_.prepared.reset();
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
    } else {
        surface.flatMap = false;
    }
    ++surfaceSession_.surfaceRevision;
    presentation_.prepared.reset();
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
