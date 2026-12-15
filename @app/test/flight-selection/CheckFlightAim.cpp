#include "FlightMapControls.hpp"
#include "FlightSelectionControls.hpp"
#include "camera/fn/FlightMotion.hpp"
#include "camera/fn/FlightProjection.hpp"
#include "surface-ray/fn/ReadSurfaceTraceRay.hpp"
#include "voxel-view/fn/FlightSafety.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <cmath>
#include <numbers>

namespace derivean::application::test {
namespace {
using engine::test::compare;
using engine::test::require;
using engine::test::terrainChecks::checked;

void checkRidgeReturn(const engine::planetRun::Snapshot& snapshot, const engine::camera::FlightView& player,
                      const engine::camera::FlightView& targeted, world::Vector3Double normal) {
    // Parallel map rays on the same +X/+Y face, ~2.8 km and ~47 km from the y = 0 ridge.
    const auto arrive = [&](const engine::camera::FlightView& view, double lateralMeters) {
        const engine::voxelView::Ray ray{{7'000'000, lateralMeters, 0}, {}, {-1, 0, 0}, 2'000'000};
        const auto target =
            checked(engine::voxelView::findFlightTarget(snapshot, ray, engine::camera::flightState(view)));
        const auto arrival = checked(engine::camera::projectFlight(target.flight, target.revision, view.viewport));
        compare(world::computeVectorLength(world::subtractVectors(arrival.forward, ray.direction)), 0,
                "map arrival aim [unit chord]", 2e-15);
        return arrival;
    };
    require(!arrive(targeted, 50'000).horizon, "Targeted flight acquired a player horizon");
    const auto edge = arrive(player, 3'000);
    require(!edge.horizon, "The ridge must use radial up");
    const auto returned = arrive(edge, 50'000);
    require(returned.horizon && returned.horizon->normal == normal, "Ridge visit permanently lost the player horizon");
    auto flight = engine::camera::flightState(returned);
    for (unsigned step = 0; step < 8; ++step) {
        flight = checked(engine::camera::moveFlight(flight, snapshot.reference.centerOfMassMeters,
                                                    {.turnRightRadians = std::numbers::pi / 4}));
        compare(world::computeDotProduct(engine::camera::flightSight(flight).second, normal), 0,
                "heading after ridge return [cosine]", 2e-15);
    }
}
} // namespace

void checkFlightAim() {
    PlanetControl planet;
    planet.start({42, 0, 16, 0}).value();
    flightMap::awaitStep(planet, 0);
    // A slightly offset +X sight in the 200-volume control intersects a broad plane tilted about 20 degrees
    // while clearing the y = 0 icosahedral edge.
    planet.setView({.longitudeRadians = 0.01}).value();
    flightMap::submit(planet);
    planet.pick(0.5, 0.5).value();
    const auto selected = planet.view().selection.value().positionMeters;
    planet.enterFlight().value();
    const auto targeted = planet.localTerrain()->flight.value();
    compare(targeted.speedMetersPerSecond, 1, "targeted entry speed [m/s]");
    const auto anchor = world::addVectors(targeted.eyeMeters, world::scaleVector(targeted.forward, 1.5));
    compare(world::computeVectorLength(world::subtractVectors(anchor, selected)), 0, "selection aim [m]", 1e-7);
    const auto matter = planet.read().snapshot->sample->matter;
    const auto trace = checked(world::readSurfaceTraceRay(matter, targeted.eyeMeters, targeted.forward));
    const auto normal = trace.crossings.at(0).outwardUnitNormal.value();
    require(world::computeDotProduct(normal, targeted.outward) < 0.99, "The control needs a tilted plane");
    planet.leaveLocalTerrain();

    planet.enterFlight(FlightAim::horizon).value();
    const auto player = planet.localTerrain()->flight.value();
    compare(player.speedMetersPerSecond, 12, "player entry speed [m/s]");
    require(player.eyeMeters == targeted.eyeMeters && player.outward == targeted.outward,
            "Looking ahead changed the cleared eye or radial axis");
    // The vanishing line of the physical plane must stay on the same row for the full turn.
    for (unsigned step = 0; step <= 8; ++step) {
        if (step) {
            planet.moveFlight({.turnRightRadians = std::numbers::pi / 4}).value();
        }
        const auto view = planet.localTerrain()->flight.value();
        const double row = (1 - std::tan(0.035) / view.tangentHalfVertical) / 2;
        require(row > 0 && row < 0.5, "The local horizontal is outside the upper half of the view");
        for (double column : {0., 0.5, 1.}) {
            const auto ray = checked(engine::camera::cameraRay(view, column, row));
            compare(world::computeDotProduct(ray.direction, normal), 0, "surface horizon [cosine]", 2e-15);
        }
    }
    const auto submitted = flightMap::submit(planet)->localTerrain->flight.value();
    planet.toggleMap().value();
    require(flightMap::submit(planet)->mapObserver->direction == submitted.forward, "Map lost the surface heading");
    planet.toggleMap().value();
    const auto restored = planet.localTerrain()->flight.value();
    require(restored == submitted, "Map return changed the surface horizon");
    checkRidgeReturn(*planet.read().snapshot, restored, targeted, normal);

    // Both an oblique crosshair and a vertical one must retain the plane and the displayed heading.
    for (double look : {-0.5, -std::numbers::pi}) {
        planet.moveFlight({.lookUpRadians = look}).value();
        const auto departure = planet.localTerrain()->flight.value();
        const auto ray = checked(engine::camera::cameraRay(departure, 0.5, 0.5));
        const auto target = checked(
            engine::voxelView::findFlightTarget(*planet.read().snapshot, ray, engine::camera::flightState(departure)));
        const auto arrival = checked(engine::camera::projectFlight(target.flight, target.revision, departure.viewport));
        require(arrival.horizon && arrival.horizon->normal == normal, "Crosshair lost the local horizon");
        compare(world::computeVectorLength(world::subtractVectors(arrival.right, departure.right)), 0,
                "crosshair heading [unit chord]", 2e-15);
        compare(world::computeVectorLength(world::subtractVectors(arrival.forward, ray.direction)), 0,
                "crosshair aim [unit chord]", 2e-15);
    }
}
} // namespace derivean::application::test
