#include "camera/fn/FlightProjection.hpp"
#include "planet-run/fn/DescribeRevision.hpp"
#include "planet/service/PlanetControl.hpp"
#include "voxel-view/fn/VoxelView.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

namespace derivean::application {
namespace {
namespace localView = engine::voxelView;

LocalTerrainControl::Frame completedFrame(const LocalTerrainControl& terrain, const PlanetControl::Frame& prepared) {
    auto local = terrain.frame();
    if (local && prepared && prepared->localTerrain && prepared->localTerrain->fullFlight == local) {
        return prepared->localTerrain;
    }
    return local;
}
} // namespace

PlanetControl::Result PlanetControl::enterLocalTerrain(std::optional<world::Vector3Double> positionMeters) {
    if (mapActive()) {
        return std::unexpected("Close the map before changing local terrain.");
    }
    const auto status = read();
    if (!status.snapshot) {
        return std::unexpected("No planet available.");
    }

    if (!positionMeters && !view_.selection) {
        return std::unexpected("Select a location on the planet first.");
    }
    const auto camera = [&]() -> std::expected<localView::View, std::string> {
        if (!positionMeters) {
            auto surface = localView::makeView(planetSource(*status.snapshot), *view_.selection);
            if (surface) {
                return surface;
            }
        }
        const auto position = positionMeters ? *positionMeters : view_.selection->positionMeters;
        const auto radial = world::subtractVectors(position, status.snapshot->reference.centerOfMassMeters);
        const auto outwardAtCenter = view_.selection ? view_.selection->centerDirection : world::Vector3Double{0, 0, 1};
        return localView::makeView(position, radial == world::Vector3Double{} ? outwardAtCenter : radial);
    }();
    if (!camera) {
        return std::unexpected(camera.error());
    }
    if (auto entered = localTerrain_.enter(*camera, viewport(), view_.daylight); !entered) {
        return entered;
    }
    flightError_.clear();
    surfaceFlight_.reset();
    flight_.reset();
    map_ = {};
    prepared_.reset();
    submitted_.reset();
    updateLocalTerrain(status.snapshot);
    return {};
}

void PlanetControl::leaveLocalTerrain() {
    if (localTerrainActive()) {
        surfaceFlight_.reset();
        flight_.reset();
        map_ = {};
        localTerrain_.leave();
        prepared_.reset();
        submitted_.reset();
    }
}

bool PlanetControl::localTerrainActive() const {
    return !mapActive() && localTerrain_.camera().has_value();
}

PlanetControl::Result PlanetControl::editLocalTerrainCamera(
    const std::expected<engine::voxelView::View, std::string>& camera) {
    if (!camera) {
        return std::unexpected(camera.error());
    }
    if (mapActive()) {
        return std::unexpected("Close the map before moving the local camera.");
    }
    if (flight_) {
        return std::unexpected("Leave flight before editing the orthographic view.");
    }
    auto changed = localTerrain_.changeCamera(*camera, viewport());
    if (changed) {
        pumpLocalTerrain();
    }
    return changed;
}

PlanetControl::Result PlanetControl::orbitLocalTerrain(double horizontalRadians, double verticalRadians) {
    const auto& camera = localTerrain_.camera();
    if (!camera) {
        return std::unexpected("Open the local terrain view first.");
    }
    return editLocalTerrainCamera(localView::orbit(*camera, horizontalRadians, verticalRadians));
}

PlanetControl::Result PlanetControl::zoomLocalTerrain(double factor) {
    const auto& camera = localTerrain_.camera();
    if (!camera) {
        return std::unexpected("Open the local terrain view first.");
    }
    return editLocalTerrainCamera(localView::zoom(*camera, factor));
}

PlanetControl::Result PlanetControl::panLocalTerrain(double horizontalMeters, double verticalMeters) {
    const auto& camera = localTerrain_.camera();
    if (!camera) {
        return std::unexpected("Open the local terrain view first.");
    }
    return editLocalTerrainCamera(localView::pan(*camera, horizontalMeters, verticalMeters));
}

PlanetControl::Result PlanetControl::setLocalTerrainDaylight(bool daylight) {
    if (!localTerrainActive()) {
        return std::unexpected("Open the local terrain view first.");
    }
    rejectSurfaceFlight("The flight lighting changed.");
    localTerrain_.setDaylight(daylight);
    pumpLocalTerrain();
    return {};
}

PlanetControl::Result PlanetControl::pickLocalTerrain(double horizontal, double vertical) {
    const auto frame = surfaceFlight_ && surfaceFlight_->source ? surfaceFlight_->departure
                       : mapActive()                            ? nullptr
                                                                : completedFrame(localTerrain_, prepared_);
    auto picked = pickLocalTerrainFrame(frame, horizontal, vertical);
    // A headless selection updates the CPU frame even if it matches the last screenshot.
    // There may never be another submission to retire a desktop inspector update.
    if (frame && presented() && frame == presented()->localTerrain) {
        localTerrain_.discardFlightPick();
    }
    return picked;
}

PlanetControl::Result PlanetControl::pickLocalTerrainFrame(const std::shared_ptr<const LocalTerrainFrame>& frame,
                                                           double horizontal, double vertical) {
    if (frame && frame->flight) {
        return pickLocalTerrainRay(frame, engine::camera::cameraRay(*frame->flight, horizontal, vertical));
    }
    if (!frame || !frame->projection) {
        return std::unexpected("Local terrain is unavailable.");
    }
    return pickLocalTerrainRay(frame, localView::cameraRay(*frame->projection, horizontal, vertical));
}

PlanetControl::Result PlanetControl::pickLocalTerrainRay(const std::shared_ptr<const LocalTerrainFrame>& frame,
                                                         const std::expected<localView::Ray, std::string>& ray) {
    if (frame->flight && (!flightActive() || !frame->appearance || !frame->snapshot ||
                          frame->snapshot->runIdentity != viewRunIdentity_ ||
                          frame->flight->revision != engine::planetRun::describeRevision(*frame->snapshot))) {
        return std::unexpected("The displayed flight view has changed.");
    }
    if (!ray) {
        return std::unexpected(ray.error());
    }
    rejectSurfaceFlight("A new inspection cancelled the surface request.");
    const auto* image = presented();
    auto picked = localTerrain_.pick(frame, *ray, image ? image->localTerrain.get() : nullptr);
    pumpLocalTerrain();
    return picked;
}

void PlanetControl::pumpLocalTerrain() {
    if (localTerrainActive() || (surfaceFlight_ && surfaceFlight_->source)) {
        updateLocalTerrain(read().snapshot);
    } else {
        localTerrain_.finishAppearance();
    }
}

void PlanetControl::updateLocalTerrain(const std::shared_ptr<const engine::planetRun::Snapshot>& snapshot) {
    if (surfaceFlight_ && surfaceFlight_->source && prepareSurfaceFlight(snapshot)) {
        return;
    }
    if (snapshot && localTerrainActive()) {
        using engine::voxelCollision::CollisionStatus;
        const bool verifyEye = flight_ && clearedFlightRevision_ != snapshot->sample->matter->fields->revision;
        const auto clearance = localTerrain_.update(snapshot, viewport(), flight_, verifyEye);
        if (clearance == CollisionStatus::clear) {
            clearedFlightRevision_ = localTerrain_.frame()->requestedRevision;
        } else if (clearance == CollisionStatus::hit) {
            leaveLocalTerrain();
            flightError_ = "Moving matter reached the camera. Select a new surface to resume flight.";
        }
    } else {
        localTerrain_.finishAppearance();
    }
}

std::shared_ptr<const LocalTerrainFrame> PlanetControl::localTerrain() const {
    if (surfaceFlight_ && surfaceFlight_->source) {
        return surfaceFlight_->departure;
    }
    auto local = mapActive() ? nullptr : completedFrame(localTerrain_, prepared_);
    const auto& picked = localTerrain_.pendingFlightPick();
    if (local && picked && presented() && local->terrain != picked->terrain) {
        return picked;
    }
    return local;
}
} // namespace derivean::application
