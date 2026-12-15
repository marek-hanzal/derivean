#include "camera/fn/FlightMotion.hpp"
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
    if (local.flight && local.snapshot == frame->status.snapshot &&
        local.flight->revision == engine::planetRun::describeRevision(*local.snapshot)) {
        return engine::camera::flightState(*local.flight);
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
    surfaceFlight_.reset();
    if (mapActive()) {
        map_.observer.reset();
        flightInspectorVisible_ = false;
    } else {
        const bool previousInspector = inspectorVisible();
        const auto* frame = presented();
        const auto camera = map_.returningCamera ? map_.returningCamera : submittedCamera(frame, viewRunIdentity_);
        if (!localTerrainActive() || !camera || (!frame && !map_.inactiveView)) {
            return std::unexpected("Wait for the local camera to appear.");
        }
        // A move and Tab can share a batch. Resume the submitted camera, including heading at either pitch limit.
        if (const auto* submitted = std::get_if<engine::camera::FlightState>(&*camera)) {
            // A newer revision may have cleared a queued move, but Tab restores the displayed eye.
            if (flight_ && flight_->eyeMeters != submitted->eyeMeters) {
                clearedFlightRevision_ = 0;
            }
            flight_ = *submitted;
            map_.observer = engine::planetView::Ray{flight_->eyeMeters, engine::camera::flightForward(*flight_)};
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
            map_.inactiveInspectorVisible = previousInspector;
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
            map_.returningCamera = *flight_;
        } else if (const auto local = localTerrain_.frame(); local && local->projection) {
            map_.returningCamera = MapCamera{*localTerrain_.camera(), local->projection};
        }
    }
    return {};
}
} // namespace derivean::application
