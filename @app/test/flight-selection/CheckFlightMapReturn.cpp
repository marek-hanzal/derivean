#include "CheckFlightMapReturn.hpp"
#include "calculation-acceptance/Expect.hpp"
#include "camera/fn/FlightMotion.hpp"
#include "camera/fn/FlightProjection.hpp"
#include "planet-run/fn/DescribeRevision.hpp"
#include "planet/service/PlanetControl.hpp"
#include "voxel-render/schema/FlightTerrain.hpp"
#include <atomic>
#include <chrono>
#include <format>
#include <future>
#include <thread>

namespace derivean::application::test {
namespace {
using namespace std::chrono_literals;
using engine::test::require;

void until(const char* stage, auto action) {
    const auto deadline = std::chrono::steady_clock::now() + 30s;
    while (!action()) {
        require(std::chrono::steady_clock::now() < deadline, stage);
        std::this_thread::sleep_for(1ms);
    }
}

void awaitStep(const PlanetControl& planet, std::uint64_t step) {
    until("missing physical commit while changing view", [&] {
        const auto status = planet.read();
        require(status.phase != engine::planetRun::Phase::failed, status.error);
        return status.phase == engine::planetRun::Phase::paused && status.snapshot &&
               status.snapshot->sample->time.step == step;
    });
}

enum class Departure { prepared, delayed, afterReturn, speedChange, speedAndWheel };

void checkReturn(Departure departure) {
    const bool afterReturn = departure == Departure::afterReturn;
    const bool alreadyPrepared = departure == Departure::prepared;
    const bool wheel = departure == Departure::speedAndWheel;
    const bool speedChange = departure == Departure::speedChange || wheel;
    std::promise<void> blocked, release, completed, firstSubmitted;
    auto started = blocked.get_future();
    auto released = release.get_future();
    auto finished = completed.get_future();
    auto firstReturn = firstSubmitted.get_future();
    std::atomic<bool> hold = false;
    std::atomic<bool> returningFromMap = false;
    bool exterior = false;
    PlanetControl planet([&](const auto&... arguments) {
        if (returningFromMap.exchange(false)) {
            firstReturn.wait_for(10s);
        }
        auto prepared = render::prepareFlightTerrain(arguments...);
        if (hold.exchange(false)) {
            exterior = prepared && !(*prepared)->native && !(*prepared)->regions.empty();
            blocked.set_value();
            released.wait_for(10s);
            completed.set_value_at_thread_exit();
        }
        return prepared;
    });
    const auto submit = [&] {
        const auto frame = planet.prepare().value();
        require(planet.publish(frame).has_value() && planet.presented() == frame.get(), "frame was not submitted");
        return frame;
    };
    planet.start({42, 0, 16, 0}).value();
    awaitStep(planet, 0);
    planet.resizeViewport(1088, 900, 1);
    submit();
    planet.pick(0.5, 0.5).value();
    planet.enterFlight().value();
    planet.moveFlight({.speedDoublings = 10}).value();
    until("initial flight did not settle", [&] {
        planet.pumpLocalTerrain();
        return planet.localTerrain()->phase == LocalTerrainPhase::ready;
    });
    submit();
    planet.pickLocalTerrain(0.5, 0.5).value();
    const auto initial = submit()->localTerrain;
    require(initial->selection && initial->reading, "missing submitted marker");
    auto camera = engine::camera::flightState(*initial->flight);
    require(camera.speedMetersPerSecond == 1024 && initial->appearance, "expected a native departure at 1024 m/s");
    if (speedChange) {
        planet.moveFlight({.speedDoublings = 1}).value();
        planet.advance(1).value();
        awaitStep(planet, 1);
    }
    const auto intermediate = planet.read().snapshot;
    hold = true;
    if (!speedChange) {
        planet.moveFlight({.outward = 1, .elapsedSeconds = 0.0625}).value();
    }
    until("expected the unsubmitted flight build", [&] {
        planet.pumpLocalTerrain();
        return started.wait_for(0s) == std::future_status::ready;
    });

    const auto finish = [&] {
        release.set_value();
        require(finished.wait_for(10s) == std::future_status::ready, "held exterior did not finish");
        planet.pumpLocalTerrain();
    };
    if (alreadyPrepared) {
        finish();
        const auto pending = planet.prepare().value();
        require(pending->localTerrain->flight->eyeMeters != camera.eyeMeters &&
                    planet.presented()->localTerrain == initial,
                "expected a prepared flight which never reached the screen");
    }
    if (speedChange) {
        const auto boundary = engine::planetRun::describeRevision(*intermediate);
        planet.advance(1, boundary.runIdentity, boundary.revision).value();
        awaitStep(planet, 2);
    }
    planet.toggleMap().value();
    const auto map = submit();
    if (!alreadyPrepared && !afterReturn) {
        finish();
    }
    require((speedChange || exterior) && map->mapObserver && map->mapObserver->originMeters == camera.eyeMeters &&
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
    returningFromMap = true;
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
    const auto first = submit();
    verify(first->localTerrain);
    require(first->localTerrain->phase == LocalTerrainPhase::stale && first->status.snapshot == intermediate,
            "first return must use the last complete physical revision");
    if (speedChange) {
        if (wheel) {
            planet.moveFlight({.speedDoublings = -1}).value();
            camera.speedMetersPerSecond = 512;
        }
        planet.moveFlight({.outward = 1, .elapsedSeconds = 0.0625}).value();
        const auto second = submit();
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
                    first->localTerrain->terrain == initial->terrain && first->localTerrain->selection &&
                    first->localTerrain->selection->voxel == initial->selection->voxel &&
                    first->localTerrain->reading &&
                    first->localTerrain->reading->positionMeters == initial->reading->positionMeters,
                "the first return must retain the previously submitted terrain");
    }
    if (afterReturn) {
        // The abandoned 64 m move finishes after a new 32 m request, before its geometry is ready.
        constexpr engine::camera::FlightMotion motion{.outward = 1, .elapsedSeconds = 0.03125};
        planet.moveFlight(motion).value();
        finish();
        const auto retained = submit();
        verify(retained->localTerrain);
        require(retained->localTerrain->flightSource == initial->flightSource &&
                    retained->localTerrain->flightTerrain == initial->flightTerrain,
                "The old request replaced the submitted surface after a new move");
        camera = engine::camera::moveFlight(camera, destination->reference.centerOfMassMeters, motion).value();
    }
    firstSubmitted.set_value();
    until("returned flight did not settle on the new revision", [&] {
        const auto submitted = submit();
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
    checkReturn(Departure::afterReturn);
    checkReturn(Departure::speedAndWheel);
    checkReturn(Departure::speedChange);
    checkReturn(Departure::prepared);
    checkReturn(Departure::delayed);
}
} // namespace derivean::application::test
