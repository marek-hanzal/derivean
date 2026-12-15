#include "camera/fn/FlightProjection.hpp"
#include "planet-run/fn/DescribeRevision.hpp"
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

std::optional<MapState::Camera> submittedCamera(const PlanetFrame* frame, std::uint64_t runIdentity) {
    if (!frame || !frame->status.snapshot || frame->status.runIdentity != runIdentity || !frame->localTerrain) {
        return std::nullopt;
    }
    const auto& local = *frame->localTerrain;
    if (local.flight && local.flightTerrain && local.snapshot == frame->status.snapshot &&
        local.flight->revision == engine::planetRun::describeRevision(*local.snapshot)) {
        return frame->localTerrain;
    }
    if (frame->localCamera && local.projection) {
        return MapCamera{*frame->localCamera, local.projection};
    }
    return std::nullopt;
}
} // namespace

bool PlanetControl::mapActive() const {
    return map_.observer.has_value();
}

PlanetControl::Result PlanetControl::toggleMap() {
    if (mapActive()) {
        map_.observer.reset();
    } else {
        const auto* frame = presented();
        const auto camera = map_.returningCamera ? map_.returningCamera : submittedCamera(frame, viewRunIdentity_);
        if (!localTerrainActive() || !camera || (!frame && !map_.inactiveView)) {
            return std::unexpected("Wait for the local camera to appear.");
        }
        // A move and Tab can share a batch. Resume the submitted camera, including heading at either pitch limit.
        if (const auto* submitted = std::get_if<LocalTerrainControl::Frame>(&*camera)) {
            if (auto restored = localTerrain_.restoreFlight(*submitted); !restored) {
                return restored;
            }
            const auto& flight = *(*submitted)->flight;
            flight_ = engine::camera::flightState(flight);
            // The map can finish a pending build. Redirect it to the submitted eye and viewport
            // together, even if a resize has already prepared a narrower image for the next draw.
            if (const auto snapshot = read().snapshot) {
                const auto& area = flight.viewport;
                localTerrain_.update(snapshot,
                                     {static_cast<int>(area.leftPixels), static_cast<int>(area.topPixels),
                                      static_cast<int>(area.widthPixels), static_cast<int>(area.heightPixels)},
                                     flight_);
            }
            map_.observer = engine::planetView::Ray{flight.eyeMeters, flight.forward};
        } else {
            const auto& local = std::get<MapCamera>(*camera);
            const auto ray = engine::voxelView::cameraRay(*local.projection, 0.5, 0.5);
            if (!ray) {
                return std::unexpected(ray.error());
            }
            const auto current = localTerrain_.frame();
            if (!current || current->projection != local.projection) {
                if (auto restored = localTerrain_.changeCamera(local.view, viewport()); !restored) {
                    return restored;
                }
            }
            map_.observer = engine::planetView::Ray{ray->originMeters, ray->direction};
        }
        if (!map_.inactiveView) {
            map_.inactiveView = initialMap(*frame, map_.observer->originMeters);
            map_.inactiveInspectorVisible = inspectorVisible_;
        }
    }
    std::swap(view_, *map_.inactiveView);
    std::swap(inspectorVisible_, map_.inactiveInspectorVisible);
    prepared_.reset();
    submitted_.reset();
    if (localTerrainActive()) {
        // A keyboard pan may precede the next draw. Use the restored scale without publishing an image.
        pumpLocalTerrain();
        map_.returningCamera.reset();
        if (flight_) {
            map_.returningCamera = localTerrain_.frame();
        } else if (const auto local = localTerrain_.frame(); local && local->projection) {
            map_.returningCamera = MapCamera{*localTerrain_.camera(), local->projection};
        }
    }
    return {};
}
} // namespace derivean::application
