#include "planet/service/LocalTerrainControl.hpp"

#include "planet-view/fn/PlanetView.hpp"
#include "planet/fn/PlanetSource.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "voxel-collision/service/CollisionSnapshot.hpp"
#include "voxel-grid/fn/VoxelGrid.hpp"
#include "voxel-view/fn/VoxelView.hpp"
#include <algorithm>

namespace derivean::application {
namespace {
bool includesAxis(double lower, double position) {
    return lower <= position && position <= lower + engine::voxelGrid::VoxelEdgeMeters;
}

std::expected<engine::planetView::Reading, std::string> inspectVoxel(
    const engine::planetView::Source& source, const engine::voxelView::Ray& ray,
    const engine::voxelCollision::CollisionContact& contact, world::Vector3Double outwardDirection) {
    const auto physicalRay = world::readSurfaceRay(source.matter, ray.originMeters, ray.direction);
    if (!physicalRay) {
        return std::unexpected(physicalRay.error());
    }
    const auto corner = engine::voxelGrid::voxelCornerMeters(contact.voxel);
    const auto crossing = std::ranges::find_if(physicalRay->crossings, [&](const auto& boundary) {
        const auto position = boundary.positionMeters;
        return boundary.distanceMeters <= ray.maximumDistanceMeters &&
               includesAxis(corner.coordinateX, position.coordinateX) &&
               includesAxis(corner.coordinateY, position.coordinateY) &&
               includesAxis(corner.coordinateZ, position.coordinateZ);
    });

    engine::planetView::Selection site{.positionMeters = contact.positionMeters, .centerDirection = outwardDirection};
    if (crossing != physicalRay->crossings.end()) {
        site.positionMeters = crossing->positionMeters;
        site.surfaceRay = engine::planetView::Ray{ray.originMeters, ray.direction};
        site.anchorMeters = crossing->positionMeters;
    }
    return engine::planetView::inspect(source, site);
}
} // namespace

void LocalTerrainControl::clearSelection() {
    selection_.reset();
    reading_.reset();
    selectionChanged_ = true;
}

LocalTerrainControl::Result LocalTerrainControl::pick(const Frame& frame, double horizontal, double vertical) {
    if (!frame || !frame->terrain || !frame->terrain->collision || !frame->projection) {
        return std::unexpected("Local terrain is unavailable.");
    }
    if (!camera_ || frame->selectionIdentity != selectionIdentity_ || frame->terrain != complete_) {
        return std::unexpected("The local terrain view has changed. Wait for the next image.");
    }
    const auto ray = engine::voxelView::cameraRay(*frame->projection, horizontal, vertical);
    if (!ray) {
        return std::unexpected(ray.error());
    }
    const auto hit = engine::voxelView::pick(*ray, frame->terrain->collision.get()).matter;
    if (hit.status == engine::voxelCollision::CollisionStatus::clear) {
        clearSelection();
        return std::unexpected("No visible voxel at that location.");
    }
    if (!hit.contact) {
        return std::unexpected("The local matter intersection is unavailable.");
    }

    auto reading = inspectVoxel(planetSource(*frame->snapshot), *ray, *hit.contact, camera_->outwardDirection);
    if (!reading) {
        return std::unexpected(reading.error());
    }
    selection_ = hit.contact;
    reading_ = std::move(*reading);
    selectionChanged_ = true;
    return {};
}
} // namespace derivean::application
