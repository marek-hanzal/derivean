#include "camera/fn/FlightHorizon.hpp"
#include "camera/fn/FlightMotion.hpp"
#include "planet/service/PlanetControl.hpp"
#include "voxel-view/fn/FlightSafety.hpp"
#include "voxel-view/fn/VoxelView.hpp"
#include <numbers>

namespace derivean::application {
bool PlanetControl::flightActive() const {
    return flight_.has_value() && localTerrainActive();
}

PlanetControl::Result PlanetControl::enterFlight(FlightAim aim) {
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
    auto initial = engine::camera::beginFlight(*site, status.snapshot->reference.centerOfMassMeters);
    if (!initial) {
        return std::unexpected(initial.error());
    }
    if (aim == FlightAim::horizon) {
        const auto horizon =
            engine::camera::entryHorizon(status.snapshot->sample->matter, status.snapshot->reference.centerOfMassMeters,
                                         site->surfaceMeters, *initial);
        if (!horizon) {
            return std::unexpected(horizon.error());
        }
        initial->preferLocalHorizon = true;
        initial->horizon = *horizon;
        // Keep the V4 player's slight downward gaze without moving the eye toward the surface.
        initial->pitchRadians = -0.035;
        initial->speedMetersPerSecond = engine::camera::playerFlightSpeedMetersPerSecond;
    }
    const double turn = aim == FlightAim::horizon && playPending_ ? std::numbers::pi / 3 : 0;
    const auto start = engine::voxelView::moveFlight(*initial, *status.snapshot, {.turnRightRadians = turn}, nullptr);
    if (!start || start->status != engine::voxelCollision::CollisionStatus::clear) {
        return std::unexpected(start ? "Cannot confirm clearance at the flight origin." : start.error());
    }
    if (auto entered = localTerrain_.enter(*site, viewport(), view_.daylight); !entered) {
        return entered;
    }
    map_ = {};
    flight_ = start->flight;
    flightInspectorVisible_ = aim != FlightAim::horizon && inspectorVisible_;
    clearedFlightRevision_ = status.snapshot->sample->matter->fields->revision;
    flightError_.clear();
    prepared_.reset();
    submitted_.reset();
    updateLocalTerrain(status.snapshot);
    return {};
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
