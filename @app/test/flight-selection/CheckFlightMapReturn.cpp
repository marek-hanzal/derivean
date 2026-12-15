#include "CheckFlightMapReturn.hpp"
#include "FlightMapControls.hpp"
#include "camera/fn/FlightMotion.hpp"
#include "camera/fn/FlightProjection.hpp"
#include "planet-run/fn/DescribeRevision.hpp"
#include "planet/service/PlanetControl.hpp"
#include "voxel-render/schema/FlightTerrain.hpp"
#include <format>

namespace derivean::application::test {
namespace {
using engine::test::require;

using flightMap::awaitStep;
using flightMap::until;

enum class Departure { prepared, delayed, afterReturn, speedChange, speedAndWheel };

void checkReturn(Departure departure) {
    const bool afterReturn = departure == Departure::afterReturn;
    const bool alreadyPrepared = departure == Departure::prepared;
    const bool wheel = departure == Departure::speedAndWheel;
    const bool speedChange = departure == Departure::speedChange || wheel;
    flightMap::Gate held, next;
    flightMap::Appearance appearance;
    PlanetControl planet(std::ref(appearance));
    const flightMap::ReleaseOnExit guard{held, &next};
    const auto initial = flightMap::departure(planet);
    auto camera = engine::camera::flightState(*initial->flight);
    require(camera.speedMetersPerSecond == 1024 && initial->appearance, "expected a native departure at 1024 m/s");
    if (speedChange) {
        planet.moveFlight({.speedDoublings = 1}).value();
        planet.advance(1).value();
        awaitStep(planet, 1);
    }
    const auto intermediate = planet.read().snapshot;
    appearance.next = &held;
    if (!speedChange) {
        planet.moveFlight({.outward = 1, .elapsedSeconds = 0.0625}).value();
    }
    until("expected the unsubmitted flight build", [&] {
        planet.pumpLocalTerrain();
        return held.started();
    });

    if (!speedChange) {
        const auto exterior = held.appearance.lock();
        require(exterior && !exterior->native && !exterior->regions.empty(), "expected an exterior-only climb");
    }
    if (alreadyPrepared) {
        held.release();
        until("held flight did not finish its internal preparation", [&] {
            return planet.prepare().value()->localTerrain->flight->eyeMeters != camera.eyeMeters;
        });
        require(planet.presented()->localTerrain == initial,
                "expected a prepared flight which never reached the screen");
    }
    if (speedChange) {
        const auto boundary = engine::planetRun::describeRevision(*intermediate);
        planet.advance(1, boundary.runIdentity, boundary.revision).value();
        awaitStep(planet, 2);
    }
    planet.toggleMap().value();
    const auto map = flightMap::submit(planet);
    if (departure == Departure::delayed) {
        held.release();
    }
    require(map->mapObserver && map->mapObserver->originMeters == camera.eyeMeters &&
                map->mapObserver->direction == initial->flight->forward && !map->localTerrain,
            "the map lost the last submitted flight");
    if (!speedChange) {
        planet.advance(1).value();
        awaitStep(planet, 1);
    }
    const auto destination = planet.read().snapshot;
    const auto latest = engine::planetRun::describeRevision(*destination);
    require(latest.revision == engine::planetRun::describeRevision(*intermediate).revision + 1,
            "expected a newer physical commit");
    appearance.next = &next;
    planet.resizeViewport(548, 708, 1);
    planet.toggleMap().value();
    const auto verify = [&](const LocalTerrainControl::Frame& local) {
        require(local && local->flight && local->snapshot && local->flightTerrain && local->error.empty(),
                "no covered terrain on map return");
        const auto& view = *local->flight;
        require(view.speedMetersPerSecond == camera.speedMetersPerSecond,
                std::format("map return at revision {} showed {} m/s, expected {} m/s", view.revision.revision,
                            view.speedMetersPerSecond, camera.speedMetersPerSecond));
        require(engine::camera::flightState(view) == camera && view.forward == engine::camera::flightForward(camera),
                std::format("map return phase {} eye X = {} m, expected {} m from the last submission",
                            static_cast<int>(local->phase), view.eyeMeters.coordinateX, camera.eyeMeters.coordinateX));
        require(view.viewport == engine::camera::FlightViewport{0, 56, 548, 524} &&
                    view.revision == engine::planetRun::describeRevision(*local->snapshot) &&
                    local->flightTerrain->revision == view.revision && local->requestedRevision == latest.revision,
                "map return mixed the resized viewport or physical snapshots");
    };
    verify(planet.localTerrain());
    if (alreadyPrepared) {
        // Two more Tab events can arrive before the first post-map submission.
        planet.toggleMap().value();
        planet.toggleMap().value();
        verify(planet.localTerrain());
    }
    if (speedChange) {
        // Let the admitted revision finish only after the new drawable has cropped the old view.
        held.release();
        until("the intermediate revision did not reach the application", [&] {
            const auto local = planet.prepare().value()->localTerrain;
            verify(local);
            return local->snapshot == intermediate;
        });
    }
    const auto first = flightMap::submit(planet);
    verify(first->localTerrain);
    require(first->localTerrain->phase == LocalTerrainPhase::stale && first->status.snapshot == intermediate,
            "first return must use the last complete physical revision");
    if (speedChange) {
        if (wheel) {
            planet.moveFlight({.speedDoublings = -1}).value();
            camera.speedMetersPerSecond = 512;
        }
        planet.moveFlight({.outward = 1, .elapsedSeconds = 0.0625}).value();
        const auto second = flightMap::submit(planet);
        require(second->localTerrain->phase == LocalTerrainPhase::stale &&
                    second->localTerrain->flightTerrain == first->localTerrain->flightTerrain,
                "the retained eye should still use the same physical image during movement");
        verify(second->localTerrain);
        planet.toggleMap().value();
        planet.toggleMap().value();
        verify(planet.localTerrain());
    } else {
        require(first->localTerrain->flightTerrain == initial->flightTerrain &&
                    first->localTerrain->flightSource == initial->flightSource &&
                    first->localTerrain->terrain == initial->terrain &&
                    flightMap::sameMarker(*first->localTerrain, *initial),
                "the first return must retain the previously submitted terrain");
    }
    if (afterReturn) {
        // The abandoned 64 m move finishes after a new 32 m request, before its geometry is ready.
        constexpr engine::camera::FlightMotion motion{.outward = 1, .elapsedSeconds = 0.03125};
        planet.moveFlight(motion).value();
        held.release();
        until("the next request did not follow the abandoned appearance", [&] {
            verify(planet.prepare().value()->localTerrain);
            return next.started();
        });
        const auto retained = flightMap::submit(planet);
        verify(retained->localTerrain);
        require(retained->localTerrain->flightSource == initial->flightSource &&
                    retained->localTerrain->flightTerrain == initial->flightTerrain,
                "The old request replaced the submitted surface after a new move");
        camera = engine::camera::moveFlight(camera, destination->reference.centerOfMassMeters, motion).value();
    }
    next.release();
    until("returned flight did not settle on the new revision", [&] {
        const auto submitted = flightMap::submit(planet);
        const auto& local = submitted->localTerrain;
        if (afterReturn && local->flight && local->flight->eyeMeters == initial->flight->eyeMeters) {
            return false;
        }
        verify(local);
        require(local->snapshot == submitted->status.snapshot, "inconsistent physical identity on return");
        return local->phase == LocalTerrainPhase::ready && local->snapshot == destination;
    });
    planet.toggleMap().value();
    planet.toggleMap().value();
    std::weak_ptr<const LocalTerrainFrame> returning = planet.localTerrain();
    planet.start({73, 0, 16, 0}).value();
    require(returning.expired() && !planet.localTerrain() && !planet.mapActive() && !planet.flightActive() &&
                !planet.toggleMap(),
            "replacement run retained the previous map return");
}
} // namespace

void checkFlightMapReturn() {
    checkFlightReversal();
    checkReturn(Departure::afterReturn);
    checkReturn(Departure::speedAndWheel);
    checkReturn(Departure::speedChange);
    checkReturn(Departure::prepared);
    checkReturn(Departure::delayed);
}
} // namespace derivean::application::test
