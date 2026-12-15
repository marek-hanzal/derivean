#include "camera/fn/FlightMotion.hpp"
#include "planet-run/fn/DescribeRevision.hpp"
#include "planet/service/PlanetControl.hpp"
#include "voxel-view/fn/FlightSafety.hpp"
#include "voxel-view/fn/VoxelView.hpp"

namespace derivean::application {
bool PlanetControl::flightActive() const {
    return flight_.has_value() && localTerrainActive();
}

PlanetControl::Result PlanetControl::enterFlight() {
    if (flightActive()) {
        return {};
    }
    if (localTerrain_.camera()) {
        return std::unexpected("Return to the globe or cut before starting a flight.");
    }
    const auto status = read();
    if (!status.snapshot || !view_.selection) {
        return std::unexpected("Select a location on the planet before starting a flight.");
    }
    const auto site = engine::voxelView::makeView(planetSource(*status.snapshot), *view_.selection);
    if (!site) {
        return std::unexpected(site.error());
    }
    const auto initial = engine::camera::beginFlight(*site, status.snapshot->reference.centerOfMassMeters);
    if (!initial) {
        return std::unexpected(initial.error());
    }
    const auto start = engine::voxelView::moveFlight(*initial, *status.snapshot, {}, nullptr);
    if (!start || start->status != engine::voxelCollision::CollisionStatus::clear) {
        return std::unexpected(start ? "Cannot confirm clearance at the flight origin." : start.error());
    }
    if (auto entered = localTerrain_.enter(*site, viewport(), view_.daylight); !entered) {
        return entered;
    }
    map_ = {};
    flight_ = *initial;
    clearedFlightRevision_ = status.snapshot->sample->matter->fields->revision;
    flightError_.clear();
    prepared_.reset();
    submitted_.reset();
    updateLocalTerrain(status.snapshot);
    return {};
}

void PlanetControl::checkFlightRevision(const LocalTerrainControl::Snapshot& snapshot) {
    using engine::voxelCollision::CollisionStatus;
    heldFlight_.reset();
    const auto local = localTerrain_.frame();
    const auto clearance = [&](const auto& source) {
        const auto result = engine::voxelView::moveFlight(*flight_, *source, {}, local->flightSource.get());
        return result ? result->status : CollisionStatus::unavailable;
    };
    // A stationary eye can lose clearance while matter evolves, including during a map visit.
    if (local->requestedRevision != clearedFlightRevision_) {
        const auto status = clearance(snapshot);
        if (status == CollisionStatus::hit) {
            leaveLocalTerrain();
            flightError_ = "Moving matter reached the camera. Select a new surface to resume flight.";
            return;
        }
        if (status == CollisionStatus::clear) {
            clearedFlightRevision_ = local->requestedRevision;
        }
    }
    // Motion follows current matter. A receding surface can still cover this eye in the old image.
    if (!local->flight || local->snapshot == snapshot || clearance(local->snapshot) != CollisionStatus::hit) {
        return;
    }
    const auto* displayed = presented();
    if (displayed && displayed->localTerrain && displayed->localTerrain->flight &&
        displayed->localTerrain->flight->viewport == local->flight->viewport) {
        heldFlight_ = displayed->localTerrain;
        return;
    }
    // A resize or a map return can leave no compatible image. Keep the current projection without terrain.
    auto pending = std::make_shared<LocalTerrainFrame>();
    pending->snapshot = snapshot;
    pending->requestedRevision = local->requestedRevision;
    pending->selectionIdentity = local->selectionIdentity;
    pending->daylight = local->daylight;
    pending->flight = local->flight;
    pending->flight->revision = engine::planetRun::describeRevision(*snapshot);
    heldFlight_ = std::move(pending);
}

PlanetControl::Result PlanetControl::moveFlight(const engine::camera::FlightMotion& motion) {
    if (!flightActive()) {
        return std::unexpected("Enter flight first.");
    }
    const auto status = read();
    if (!status.snapshot || status.runIdentity != viewRunIdentity_) {
        return std::unexpected("The flight's planet is unavailable.");
    }
    // The requested pose remains independent of the last complete image while coverage catches up.
    const auto local = localTerrain();
    const auto moved =
        engine::voxelView::moveFlight(*flight_, *status.snapshot, motion, local ? local->flightSource.get() : nullptr);
    if (!moved) {
        return std::unexpected(moved.error());
    }
    if (moved->flight != *flight_) {
        rejectSurfaceFlight("Flight controls cancelled the surface request.");
        flight_ = moved->flight;
        prepared_.reset();
        updateLocalTerrain(status.snapshot);
    }
    return {};
}
} // namespace derivean::application
