#include "CheckFlightMapReturn.hpp"
#include "calculation-acceptance/Expect.hpp"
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
} // namespace

void checkFlightMapReturn() {
    std::promise<void> blocked, release, completed;
    auto started = blocked.get_future();
    auto released = release.get_future();
    auto finished = completed.get_future();
    std::atomic<bool> hold = false;
    bool exterior = false;
    PlanetControl planet([&](const auto&... arguments) {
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
    const auto initial = submit()->localTerrain;
    const auto camera = engine::camera::flightState(*initial->flight);
    require(camera.speedMetersPerSecond == 1024 && initial->appearance, "expected a native departure at 1024 m/s");
    hold = true;
    planet.moveFlight({.outward = 1, .elapsedSeconds = 0.0625}).value();
    until("expected the new exterior 64 m above the original eye", [&] {
        planet.pumpLocalTerrain();
        return started.wait_for(0s) == std::future_status::ready;
    });

    planet.toggleMap().value();
    const auto map = submit();
    release.set_value();
    require(exterior && map->mapObserver && map->mapObserver->originMeters == camera.eyeMeters &&
                map->mapObserver->direction == initial->flight->forward && !map->localTerrain,
            "the map lost the last submitted flight");
    require(finished.wait_for(10s) == std::future_status::ready, "held exterior did not finish during the map");
    planet.pumpLocalTerrain();
    planet.advance(1).value();
    awaitStep(planet, 1);
    const auto destination = planet.read().snapshot;
    const auto latest = engine::planetRun::describeRevision(*destination);
    require(latest.revision == initial->flight->revision.revision + 1, "expected one physical commit during the map");
    planet.resizeViewport(548, 708, 1);
    planet.toggleMap().value();
    const auto verify = [&](const LocalTerrainControl::Frame& local) {
        require(local && local->flight && local->snapshot && local->flightTerrain && local->error.empty(),
                "no covered terrain on map return");
        const auto& view = *local->flight;
        require(engine::camera::flightState(view) == camera && view.forward == initial->flight->forward,
                std::format("map return phase {} eye X = {} m, expected {} m from the last submission",
                            static_cast<int>(local->phase), view.eyeMeters.coordinateX, camera.eyeMeters.coordinateX));
        require(view.viewport == engine::camera::FlightViewport{0, 56, 548, 524} &&
                    view.revision == engine::planetRun::describeRevision(*local->snapshot) &&
                    local->flightTerrain->revision == view.revision && local->requestedRevision == latest.revision,
                "map return mixed the resized viewport or physical snapshots");
    };
    verify(planet.localTerrain());
    const auto first = submit();
    verify(first->localTerrain);
    require(first->localTerrain->phase == LocalTerrainPhase::stale && first->status.snapshot == initial->snapshot &&
                first->localTerrain->flightTerrain == initial->flightTerrain,
            "the first return must retain the previously submitted terrain");
    until("returned flight did not settle on the new revision", [&] {
        const auto submitted = submit();
        const auto& local = submitted->localTerrain;
        verify(local);
        require(local->snapshot == submitted->status.snapshot, "inconsistent physical identity on return");
        return local->phase == LocalTerrainPhase::ready && local->snapshot == destination;
    });
}
} // namespace derivean::application::test
