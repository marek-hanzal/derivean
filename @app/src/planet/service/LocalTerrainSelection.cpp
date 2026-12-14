#include "planet/service/LocalTerrainControl.hpp"

#include "planet/fn/PlanetSource.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include "voxel-collision/service/CollisionSnapshot.hpp"
#include "voxel-view/fn/VoxelView.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

namespace derivean::application {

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
    const auto end = world::addVectors(ray->originMeters, world::scaleVector(ray->direction, ray->maximumDistanceMeters));
    const auto hit = frame->terrain->collision->castRay(ray->originMeters, end);
    if (hit.status == engine::voxelCollision::CollisionStatus::clear) {
        clearSelection();
        return std::unexpected("No visible voxel at that location.");
    }
    if (!hit.contact) {
        return std::unexpected("The local matter intersection is unavailable.");
    }

    const engine::planetView::Selection site{.positionMeters = hit.contact->positionMeters,
                                             .centerDirection = camera_->outwardDirection};
    auto reading = engine::planetView::inspect(planetSource(*frame->snapshot), site);
    if (!reading) {
        return std::unexpected(reading.error());
    }
    selection_ = hit.contact;
    reading_ = std::move(*reading);
    selectionChanged_ = true;
    return {};
}
} // namespace derivean::application
