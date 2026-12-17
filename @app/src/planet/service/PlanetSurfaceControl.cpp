// Cohesive PlanetControl 3D surface landing, map sync, and teleport operations (311 lines).
#include "camera/fn/CameraOperations.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "gravity/fn/Gravity.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "planet/fn/BuildSurfacePlayerMarker.hpp"
#include "planet/fn/SampleSurfaceExplorerSkinTemperature.hpp"
#include "planet/service/PlanetControl.hpp"
#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-chunk-stream/fn/UpdateSurfaceChunkStream.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <numbers>

namespace derivean::application {
namespace {

using namespace engine::surfaceExplorer;

[[nodiscard]] double resolveLocalGravity(const engine::planetRun::Snapshot& snapshot,
                                         const core::Vector3Double& positionMeters) noexcept {
    if (snapshot.mechanics.field) {
        if (const auto sample = simulation::gravity::gravityAt(snapshot.mechanics.field, positionMeters); sample) {
            const double magnitude = core::computeVectorLength(sample->accelerationMetersPerSecondSquared);
            if (std::isfinite(magnitude) && magnitude > 0.05) {
                return magnitude;
            }
        }
    }
    return 9.81;
}

} // namespace

PlanetControl::~PlanetControl() = default;

void PlanetControl::resetSurfaceState() {
    cancelAsynchronousSurfaceFlowCatchUp();
    surface_ = {};
    if (surfaceCollision_) {
        surfaceCollision_->invalidateTerrain();
    }
    surfaceFlowStore_.reset();
    liveBolideSystem_.reset();
    liveSeismicSystem_.reset();
    lastVisibleChunkCount_ = 0U;
    lastMixedChunkCount_ = 0U;
    lastWallCount_ = 0U;
    lastSurfaceFlowMilliseconds_ = 0.0;
    lastSurfaceCollisionMilliseconds_ = 0.0;
    lastSurfaceHorizontalSpeedMetersPerSecond_ = 0.0;
    hasSurfaceHorizontalMotionTimestamp_ = false;
    ++surfaceRevision_;
}

void PlanetControl::synchronizeSurfaceWithSnapshot(const engine::planetRun::Snapshot& snapshot) {
    if (!surface_.active) {
        return;
    }
    const double radiusMeters = snapshot.reference.meanSurfaceRadiusMeters;
    const std::uint64_t previousBaseRevision = surface_.relief ? surface_.relief->baseRevision : 0U;
    auto nextRelief = prepareSurfaceRelief(snapshot, surface_.relief);
    const bool baseChanged =
        nextRelief && nextRelief != surface_.relief && nextRelief->baseRevision != previousBaseRevision;
    if (baseChanged) {
        if (surface_.relief) {
            reconcileSurfaceSupport(surface_.explorer, radiusMeters, *surface_.relief, *nextRelief);
        } else {
            settleSurfaceLanding(surface_.explorer, radiusMeters, *nextRelief);
        }
        surface_.relief = std::move(nextRelief);
        if (surfaceCollision_) {
            surfaceCollision_->invalidateTerrain();
        }
    }
    refreshLocalSurfaceFlowPatch(snapshot, baseChanged);
    synchronizeLiveBolideState(snapshot);
    synchronizeLiveSeismicState(snapshot);
    refreshSurfaceGroundReadings(surface_, radiusMeters);
    updateSurfaceChunkStream(surface_.chunkStream, surface_.explorer.chartMeters, surface_.explorer.altitudeMeters);
    surface_.playerMarker = buildSurfacePlayerMarker(surface_.explorer, radiusMeters);
    const auto direction = surfaceExplorerDirection(surface_.explorer, radiusMeters);
    const double playerRadius = radiusMeters + surface_.groundElevationMeters + surface_.explorer.altitudeMeters;
    surface_.localGravityMetersPerSecondSquared = resolveLocalGravity(
        snapshot, {direction.x * playerRadius, direction.y * playerRadius, direction.z * playerRadius});
    surface_.surfaceRevision = surfaceRevision_;
}

void PlanetControl::refreshSurfaceSelection(const engine::planetRun::Snapshot& snapshot) {
    if (!snapshot.sample || !snapshot.sample->matter) {
        return;
    }
    const double radiusMeters = snapshot.reference.meanSurfaceRadiusMeters;
    const auto direction = surfaceExplorerDirection(surface_.explorer, radiusMeters);
    const core::Vector3Double unitDirection{direction.x, direction.y, direction.z};
    const auto query = world::querySurfaceAtDirection(*snapshot.sample->matter, unitDirection);
    // Match PlanetView::surfaceContactPosition (1e-12 * radius inward) so IEEE-754 rounding never classifies
    // the surface as vacuum while keeping depthBelowSurfaceMeters <= 1e-3 meters for outer skin queries.
    const double sampleRadius = std::max(0.0, query.surfaceRadiusMeters * (1.0 - 1.0e-12));
    view_.selection = engine::planetView::Selection{
        .positionMeters = core::scaleVector(query.unitDirection, sampleRadius),
        .surfaceDirectionUnit = query.unitDirection,
        .columnIndex = query.columnIndex,
        .depthMeters = 0.0,
    };
}

PlanetControl::Result PlanetControl::enterLocalSurface(std::optional<core::Vector3Double> targetDirection,
                                                       bool startFlying, double startAltitudeMeters,
                                                       std::optional<double> yawRadians,
                                                       std::optional<double> pitchRadians) {
    const auto status = read();
    if (!status.snapshot || !status.snapshot->sample || !status.snapshot->sample->matter) {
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
    } else if (view_.selection) {
        const auto& unit = view_.selection->surfaceDirectionUnit;
        landingDirection = glm::normalize(glm::dvec3{unit.coordinateX, unit.coordinateY, unit.coordinateZ});
    } else {
        const auto cameraPosition =
            engine::camera::computeActiveCameraPosition(engine::planetView::toCameraState(view_));
        landingDirection = glm::normalize(glm::dvec3(cameraPosition));
    }

    auto relief = prepareSurfaceRelief(snapshot, surface_.relief);
    if (!relief) {
        return std::unexpected("Could not prepare Voronoi surface relief.");
    }
    if (!surfaceCollision_) {
        surfaceCollision_ = std::make_unique<SurfacePlayerCollision>();
    } else {
        surfaceCollision_->invalidateTerrain();
    }

    const std::uint64_t matterRevision = snapshot.sample->matter->fields->revision;
    const bool sameFlowSession = surfaceFlowStore_ && surfaceFlowStore_->sourceRunIdentity == snapshot.runIdentity &&
                                 surfaceFlowStore_->sourceMatterRevision == matterRevision;
    surface_.active = true;
    surface_.mapOverlayOpen = false;
    surface_.flatMap = false;
    surface_.showVoxelGrid = true;
    surface_.liveTimePlaying = true;
    surface_.localElapsedSeconds = sameFlowSession ? surfaceFlowStore_->sessionElapsedSeconds : 0.0;
    surface_.flashlightMode = render::world::SurfaceFlashlightMode::Off;
    surface_.relief = std::move(relief);
    surface_.explorer = placeSurfaceExplorer(landingDirection);
    if (yawRadians && std::isfinite(*yawRadians)) {
        surface_.explorer.yawRadians = *yawRadians;
    }
    if (pitchRadians && std::isfinite(*pitchRadians)) {
        constexpr double pitchLimitRadians = 89.0 * std::numbers::pi / 180.0;
        surface_.explorer.pitchRadians = std::clamp(*pitchRadians, -pitchLimitRadians, pitchLimitRadians);
    }
    refreshLocalSurfaceFlowPatch(snapshot, true);
    settleSurfaceLanding(surface_.explorer, radiusMeters, *surface_.relief);
    surface_.explorer.flying = startFlying || startAltitudeMeters > 0.0;
    surface_.explorer.altitudeMeters = std::min(startAltitudeMeters, maximumSurfaceAltitudeMeters);
    surface_.chunkStream = {};
    ++surfaceRevision_;
    synchronizeSurfaceWithSnapshot(snapshot);
    refreshSurfaceSelection(snapshot);
    prepared_.reset();
    return {};
}

PlanetControl::Result PlanetControl::leaveLocalSurface() {
    cancelAsynchronousSurfaceFlowCatchUp();
    lastSurfaceHorizontalSpeedMetersPerSecond_ = 0.0;
    hasSurfaceHorizontalMotionTimestamp_ = false;
    if (!surface_.active) {
        return {};
    }
    const auto status = read();
    if (status.snapshot) {
        const double radiusMeters = status.snapshot->reference.meanSurfaceRadiusMeters;
        const auto direction = surfaceExplorerDirection(surface_.explorer, radiusMeters);
        const auto geographic =
            simulation::sphere::computeGeographicCoordinatesDegrees({direction.x, direction.y, direction.z});
        constexpr double radiansPerDegree = std::numbers::pi / 180.0;
        view_ = engine::planetView::setViewSphericalAngles(view_, -geographic.longitudeDegrees * radiansPerDegree,
                                                           geographic.latitudeDegrees * radiansPerDegree);
        refreshSurfaceSelection(*status.snapshot);
    }
    view_.flatMap = false;
    surface_.active = false;
    surface_.mapOverlayOpen = false;
    surface_.flatMap = false;
    ++surfaceRevision_;
    prepared_.reset();
    return {};
}

PlanetControl::Result PlanetControl::setSurfaceMapOverlay(bool open) {
    if (!surface_.active) {
        return setFlatMap(open);
    }
    surface_.mapOverlayOpen = open;
    if (open) {
        const auto status = read();
        if (status.snapshot) {
            const auto direction =
                surfaceExplorerDirection(surface_.explorer, status.snapshot->reference.meanSurfaceRadiusMeters);
            const auto geographic =
                simulation::sphere::computeGeographicCoordinatesDegrees({direction.x, direction.y, direction.z});
            constexpr double radiansPerDegree = std::numbers::pi / 180.0;
            view_.flatCenterLongitudeRadians = geographic.longitudeDegrees * radiansPerDegree;
            view_.flatCenterLatitudeRadians = geographic.latitudeDegrees * radiansPerDegree;
            view_ = engine::planetView::setViewSphericalAngles(view_, -geographic.longitudeDegrees * radiansPerDegree,
                                                               geographic.latitudeDegrees * radiansPerDegree);
        }
        view_.flatMap = true;
        view_ = engine::planetView::clampFlatMapView(view_, currentViewportAspectRatio());
        surface_.flatMap = true;
    } else {
        surface_.flatMap = false;
    }
    ++surfaceRevision_;
    prepared_.reset();
    return {};
}

PlanetControl::Result PlanetControl::toggleSurfaceMapOverlay() {
    return setSurfaceMapOverlay(!surface_.mapOverlayOpen);
}

PlanetControl::Result PlanetControl::setSurfaceFlatMap(bool enabled) {
    return setSurfaceMapOverlay(enabled);
}

PlanetControl::Result PlanetControl::toggleSurfaceFlatMap() {
    return toggleSurfaceMapOverlay();
}

PlanetControl::Result PlanetControl::teleportSurface(core::Vector3Double unitDirection) {
    const auto status = read();
    if (!status.snapshot || !surface_.active) {
        return std::unexpected("Enter 3D surface mode before teleporting.");
    }
    const double length = core::computeVectorLength(unitDirection);
    if (!std::isfinite(length) || length <= 0.0) {
        return std::unexpected("Teleport direction must be finite and nonzero.");
    }
    const glm::dvec3 normalized{unitDirection.coordinateX / length, unitDirection.coordinateY / length,
                                unitDirection.coordinateZ / length};
    const double radiusMeters = status.snapshot->reference.meanSurfaceRadiusMeters;
    const double preservedAltitude = surface_.explorer.flying ? surface_.explorer.altitudeMeters : 0.0;
    surface_.explorer = relocateSurfaceExplorer(surface_.explorer, normalized, radiusMeters);
    lastSurfaceHorizontalSpeedMetersPerSecond_ = 0.0;
    hasSurfaceHorizontalMotionTimestamp_ = false;
    refreshLocalSurfaceFlowPatch(*status.snapshot, true);
    if (surface_.relief) {
        settleSurfaceLanding(surface_.explorer, radiusMeters, *surface_.relief);
    }
    surface_.explorer.altitudeMeters = std::min(preservedAltitude, maximumSurfaceAltitudeMeters);
    surface_.mapOverlayOpen = false;
    surface_.flatMap = false;
    surface_.chunkStream = {};
    if (surfaceCollision_) {
        surfaceCollision_->invalidateTerrain();
    }
    ++surfaceRevision_;
    synchronizeSurfaceWithSnapshot(*status.snapshot);
    refreshSurfaceSelection(*status.snapshot);
    prepared_.reset();
    return {};
}

PlanetControl::Result PlanetControl::teleportSurfacePixel(double horizontal, double vertical) {
    if (!surface_.active || !surface_.mapOverlayOpen) {
        return pickPixel(horizontal, vertical);
    }
    const auto status = read();
    const auto* frame = presented() ? presented() : prepared_.get();
    if (!status.snapshot || !frame || frame->viewport.w <= 0 || frame->viewport.h <= 0) {
        return std::unexpected("No map on screen.");
    }
    const double normalizedX = (horizontal - static_cast<double>(frame->viewport.x)) / frame->viewport.w;
    const double normalizedY = (vertical - static_cast<double>(frame->viewport.y)) / frame->viewport.h;
    if (!(normalizedX >= 0.0 && normalizedX <= 1.0 && normalizedY >= 0.0 && normalizedY <= 1.0)) {
        return std::unexpected("The pixel is outside the map viewport.");
    }
    auto picked = engine::planetView::pickScreen(*status.snapshot, view_, frame->aspectRatio, normalizedX, normalizedY);
    if (!picked) {
        return std::unexpected(std::move(picked.error()));
    }
    return teleportSurface(picked->surfaceDirectionUnit);
}

} // namespace derivean::application
