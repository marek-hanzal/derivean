#include "planet/service/PlanetControl.hpp"
#include "voxel-view/fn/VoxelView.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

namespace derivean::application {
namespace {
engine::planetView::View initialMap(const PlanetFrame& frame, world::Vector3Double positionMeters) {
    auto view = frame.view;
    view.section.reset();
    view.zoom = 1;
    const auto radial = world::subtractVectors(positionMeters, frame.status.snapshot->reference.centerOfMassMeters);
    const double horizontal = std::hypot(radial.coordinateX, radial.coordinateY);
    if (horizontal > 0) {
        view.longitudeRadians = std::atan2(radial.coordinateY, radial.coordinateX);
    }
    if (horizontal > 0 || radial.coordinateZ != 0) {
        view.latitudeRadians = std::atan2(radial.coordinateZ, horizontal);
    }
    return view;
}
} // namespace

bool PlanetControl::mapActive() const {
    return map_.observer.has_value();
}

PlanetControl::Result PlanetControl::toggleMap() {
    if (mapActive() || (map_.returningObserver && localTerrainActive())) {
        map_.observer.swap(map_.returningObserver);
    } else {
        const auto* frame = presented();
        if (!frame || !frame->status.snapshot || !frame->localCamera || !frame->localTerrain ||
            !frame->localTerrain->projection || frame->status.runIdentity != viewRunIdentity_ ||
            !localTerrainActive()) {
            return std::unexpected("Wait for the local camera to appear.");
        }
        const auto ray = engine::voxelView::cameraRay(*frame->localTerrain->projection, 0.5, 0.5);
        if (!ray) {
            return std::unexpected(ray.error());
        }
        // A drag and Tab can share a batch. Resume the submitted camera, including its pan and zoom.
        const auto current = localTerrain_.frame();
        if (!current || current->projection != frame->localTerrain->projection) {
            if (auto restored = localTerrain_.changeCamera(*frame->localCamera, frame->viewport); !restored) {
                return restored;
            }
        }
        map_.observer = engine::planetView::Ray{ray->originMeters, ray->direction};
        if (!map_.inactiveView) {
            map_.inactiveView = initialMap(*frame, ray->originMeters);
            map_.inactiveInspectorVisible = inspectorVisible_;
        }
    }
    std::swap(view_, *map_.inactiveView);
    std::swap(inspectorVisible_, map_.inactiveInspectorVisible);
    prepared_.reset();
    submitted_.reset();
    return {};
}
} // namespace derivean::application
