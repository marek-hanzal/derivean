#include "planet/service/LocalTerrainControl.hpp"

#include "planet-view/fn/PlanetView.hpp"
#include "planet/fn/LocalTerrainCrossing.hpp"
#include "planet/fn/LocalTerrainRay.hpp"
#include "planet/fn/PlanetSource.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "voxel-collision/service/CollisionSnapshot.hpp"
#include "voxel-grid/fn/VoxelGrid.hpp"
#include "voxel-view/fn/VoxelView.hpp"

namespace derivean::application {
namespace {
std::expected<engine::planetView::Reading, std::string> inspectVoxel(
    const engine::planetView::Source& source, const engine::voxelView::Ray& ray,
    const engine::voxelCollision::CollisionContact& contact, world::Vector3Double outwardDirection) {
    const auto physicalRay = world::readSurfaceRay(source.matter, ray.originMeters, ray.direction);
    if (!physicalRay) {
        return std::unexpected(physicalRay.error());
    }
    const auto corner = engine::voxelGrid::voxelCornerMeters(contact.voxel);
    const auto* crossing = findLocalTerrainCrossing(physicalRay->crossings, corner, ray.maximumDistanceMeters);

    engine::planetView::Selection site{.positionMeters = contact.positionMeters, .centerDirection = outwardDirection};
    if (crossing) {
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

LocalTerrainControl::Result LocalTerrainControl::pick(const Frame& frame, const engine::voxelView::Ray& ray) {
    if (!frame || !frame->terrain || !frame->terrain->collision || (!frame->flight && !frame->projection)) {
        return std::unexpected("Local terrain is unavailable.");
    }
    if (!camera_ || frame->selectionIdentity != selectionIdentity_ || frame->terrain != complete_) {
        return std::unexpected("The local terrain view has changed. Wait for the next image.");
    }
    const auto nativeRay = nativeSelectionRay(*frame, ray);
    const auto hit = engine::voxelView::pick(nativeRay, frame->terrain->collision.get()).matter;
    if (hit.status == engine::voxelCollision::CollisionStatus::clear) {
        clearSelection();
        return std::unexpected("No visible voxel at that location.");
    }
    if (!hit.contact) {
        return std::unexpected("The local matter intersection is unavailable.");
    }

    const auto outward = frame->flight ? frame->flight->outward : camera_->outwardDirection;
    auto reading = inspectVoxel(planetSource(*frame->snapshot), nativeRay, *hit.contact, outward);
    if (!reading) {
        return std::unexpected(reading.error());
    }
    selection_ = hit.contact;
    reading_ = std::move(*reading);
    selectionChanged_ = true;
    return {};
}
} // namespace derivean::application
