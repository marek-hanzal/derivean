#include "planet/fn/BuildSurfacePlayerMarker.hpp"
#include "planet/fn/SurfaceFlowSessionOperations.hpp"
#include "planet/service/PlanetControl.hpp"
#include "surface-chunk-stream/fn/UpdateSurfaceChunkStream.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/ApplySurfaceAimTeleport.hpp"
#include "surface-explorer/fn/ResolveSurfaceAimTeleport.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"
#include "surface-relief/fn/BuildAuthoritativeCrustalReliefData.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "surface-relief/fn/SampleAuthoritativeSurfaceElevation.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

namespace derivean::application {
namespace {

using namespace engine::surfaceExplorer;

[[nodiscard]] double resolveLocalGravity(const engine::planetRun::Snapshot& snapshot,
                                         const core::Vector3Double& /*positionMeters*/) noexcept {
    const double magnitude = snapshot.surfaceGravityMetersPerSecondSquared();
    return (std::isfinite(magnitude) && magnitude > 0.05) ? magnitude : 9.81;
}

} // namespace

void PlanetControl::synchronizeSurfaceWithSnapshot(const engine::planetRun::Snapshot& snapshot) {
    auto& surface = surfaceSession_.surface;
    if (!surface.active) {
        return;
    }
    const double radiusMeters = snapshot.reference.meanSurfaceRadiusMeters;
    const std::uint64_t previousBaseRevision = surface.relief ? surface.relief->baseRevision : 0U;
    const auto warmedCrustalRelief = (!surface.relief || surface.relief->sourceRunIdentity != snapshot.runIdentity ||
                                      surface.relief->sourceMatterRevision != snapshot.revision())
                                         ? acquireAuthoritativeCrustalReliefData(snapshot, ensureInteractiveWorkQueue())
                                         : nullptr;
    static_cast<void>(warmedCrustalRelief);
    auto nextRelief = prepareSurfaceRelief(snapshot, surface.relief);
    const bool baseChanged =
        nextRelief && nextRelief != surface.relief && nextRelief->baseRevision != previousBaseRevision;
    if (baseChanged) {
        if (surface.relief) {
            reconcileSurfaceSupport(surface.explorer, radiusMeters, *surface.relief, *nextRelief);
        } else {
            settleSurfaceLanding(surface.explorer, radiusMeters, *nextRelief);
        }
        surface.relief = std::move(nextRelief);
        if (surfaceSession_.surfaceCollision) {
            surfaceSession_.surfaceCollision->invalidateTerrain();
        }
    }
    refreshLocalSurfaceFlowPatch(snapshot, baseChanged);
    synchronizeLiveBolideState(snapshot);
    synchronizeLiveSeismicState(snapshot);
    applySurfaceExplorerGroundReadings(surface, radiusMeters);
    updateSurfaceChunkStream(surface.chunkStream, surface.explorer.chartMeters, surface.explorer.altitudeMeters);
    surface.playerMarker = buildSurfacePlayerMarker(surface.explorer, radiusMeters);
    const auto direction = surfaceExplorerDirection(surface.explorer, radiusMeters);
    const double playerRadius = radiusMeters + surface.groundElevationMeters + surface.explorer.altitudeMeters;
    surface.localGravityMetersPerSecondSquared = resolveLocalGravity(
        snapshot, {direction.x * playerRadius, direction.y * playerRadius, direction.z * playerRadius});
    surface.surfaceLandingGeneration = surfaceSession_.surfaceLandingGeneration;
    surface.surfaceRevision = surfaceSession_.surfaceRevision;
}

void PlanetControl::refreshSurfaceSelection(const engine::planetRun::Snapshot& snapshot) {
    if (snapshot.surfaceGrid() == nullptr) {
        return;
    }
    const double radiusMeters = snapshot.reference.meanSurfaceRadiusMeters;
    const auto direction = surfaceExplorerDirection(surfaceSession_.surface.explorer, radiusMeters);
    const core::Vector3Double unitDirection = core::normalizeVector({direction.x, direction.y, direction.z});
    const auto datum = engine::surfaceExplorer::sampleAuthoritativeSurfaceDatum(snapshot, unitDirection, true,
                                                                                surfaceSession_.surface.relief.get());
    const std::uint32_t columnIndex = world::voronoiSphere::locateVoronoiCell(*snapshot.surfaceGrid(), unitDirection);
    const double sampleRadius = std::max(0.0, datum.surfaceRadiusMeters * (1.0 - 1.0e-12));
    viewport_.view.selection = engine::planetView::Selection{
        .positionMeters = core::scaleVector(unitDirection, sampleRadius),
        .surfaceDirectionUnit = unitDirection,
        .columnIndex = columnIndex,
        .depthMeters = 0.0,
        .followsSurfaceDepth = true,
    };
}

PlanetControl::Result PlanetControl::teleportSurface(core::Vector3Double unitDirection) {
    const auto status = read();
    auto& surface = surfaceSession_.surface;
    if (!status.snapshot || !surface.active) {
        return std::unexpected("Enter 3D surface mode before teleporting.");
    }
    const double length = core::computeVectorLength(unitDirection);
    if (!std::isfinite(length) || length <= 0.0) {
        return std::unexpected("Teleport direction must be finite and nonzero.");
    }
    const glm::dvec3 normalized{unitDirection.coordinateX / length, unitDirection.coordinateY / length,
                                unitDirection.coordinateZ / length};
    const double radiusMeters = status.snapshot->reference.meanSurfaceRadiusMeters;
    const double preservedAltitude = surface.explorer.flying ? surface.explorer.altitudeMeters : 0.0;
    surface.explorer = relocateSurfaceExplorer(surface.explorer, normalized, radiusMeters);
    surfaceSession_.lastHorizontalSpeedMetersPerSecond = 0.0;
    surfaceSession_.hasHorizontalMotionTimestamp = false;
    refreshLocalSurfaceFlowPatch(*status.snapshot, true);
    if (surface.relief) {
        settleSurfaceLanding(surface.explorer, radiusMeters, *surface.relief);
    }
    surface.explorer.altitudeMeters = std::min(preservedAltitude, maximumSurfaceAltitudeMeters);
    surface.mapOverlayOpen = false;
    surface.flatMap = false;
    surface.chunkStream = {};
    if (surfaceSession_.surfaceCollision) {
        surfaceSession_.surfaceCollision->invalidateTerrain();
    }
    ++surfaceSession_.surfaceLandingGeneration;
    surface.surfaceLandingGeneration = surfaceSession_.surfaceLandingGeneration;
    ++surfaceSession_.surfaceRevision;
    synchronizeSurfaceWithSnapshot(*status.snapshot);
    refreshSurfaceSelection(*status.snapshot);
    presentation_.prepared.reset();
    return {};
}

PlanetControl::Result PlanetControl::teleportSurfaceAim() {
    const auto status = read();
    auto& surface = surfaceSession_.surface;
    if (!status.snapshot || !surface.active) {
        return std::unexpected("Enter 3D surface mode before teleporting.");
    }
    const auto& snapshot = *status.snapshot;
    const std::uint64_t snapshotMatterRevision = snapshot.revision();
    if (!surface.relief || surface.relief->sourceRunIdentity != snapshot.runIdentity ||
        surface.relief->sourceMatterRevision != snapshotMatterRevision) {
        synchronizeSurfaceWithSnapshot(snapshot);
    }
    const double radiusMeters = snapshot.reference.meanSurfaceRadiusMeters;
    const auto destination = resolveSurfaceAimTeleport(surface.explorer, surface.relief.get(), radiusMeters);
    if (!destination) {
        return {};
    }
    surface.explorer = applySurfaceAimTeleport(surface.explorer, *destination, radiusMeters, surface.relief.get());
    surfaceSession_.lastHorizontalSpeedMetersPerSecond = 0.0;
    surfaceSession_.hasHorizontalMotionTimestamp = false;
    surface.mapOverlayOpen = false;
    surface.flatMap = false;
    if (surfaceSession_.surfaceCollision) {
        surfaceSession_.surfaceCollision->invalidateTerrain();
    }
    if (destination->requiresLongRangeReanchor) {
        surface.chunkStream = {};
        ++surfaceSession_.surfaceLandingGeneration;
        surface.surfaceLandingGeneration = surfaceSession_.surfaceLandingGeneration;
    }
    ++surfaceSession_.surfaceRevision;
    synchronizeSurfaceWithSnapshot(snapshot);
    refreshSurfaceSelection(snapshot);
    presentation_.prepared.reset();
    return {};
}

PlanetControl::Result PlanetControl::teleportSurfacePixel(double horizontal, double vertical) {
    if (!surfaceSession_.surface.active || !surfaceSession_.surface.mapOverlayOpen) {
        return pickPixel(horizontal, vertical);
    }
    const auto status = read();
    const auto* frame = presented() ? presented() : presentation_.prepared.get();
    if (!status.snapshot || !frame || frame->viewport.w <= 0 || frame->viewport.h <= 0) {
        return std::unexpected("No map on screen.");
    }
    const double normalizedHorizontal = (horizontal - static_cast<double>(frame->viewport.x)) / frame->viewport.w;
    const double normalizedVertical = (vertical - static_cast<double>(frame->viewport.y)) / frame->viewport.h;
    if (!(normalizedHorizontal >= 0.0 && normalizedHorizontal <= 1.0 && normalizedVertical >= 0.0 &&
          normalizedVertical <= 1.0)) {
        return std::unexpected("The pixel is outside the map viewport.");
    }
    auto picked = engine::planetView::pickScreen(*status.snapshot, viewport_.view, frame->aspectRatio,
                                                 normalizedHorizontal, normalizedVertical);
    if (!picked) {
        return std::unexpected(std::move(picked.error()));
    }
    return teleportSurface(picked->surfaceDirectionUnit);
}

} // namespace derivean::application
