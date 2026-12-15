#include "FlightMapControls.hpp"
#include "FlightSelectionControls.hpp"
#include "camera/fn/FlightMotion.hpp"
#include "camera/fn/FlightProjection.hpp"
#include "planet-run/fn/DescribeRevision.hpp"
#include "voxel-render/schema/FlightTerrain.hpp"
#include <atomic>
#include <future>
#include <numbers>

namespace derivean::application::test {
void checkFlightMapReturn() {
    using engine::test::require;
    std::future<void> ready;
    std::atomic<bool> held = false;
    PlanetControl planet(render::prepareFlightTerrain,
                         [&](const auto& source, const auto* previous, std::stop_token stop) {
                             if (source.revision.time.step == 1) {
                                 held = true;
                                 require(ready.wait_for(std::chrono::seconds(10)) == std::future_status::ready,
                                         "coverage release timed out");
                             }
                             return engine::terrainDetail::buildCoverage(source, previous, stop);
                         });
    // Breaking the promise on failure releases the worker before PlanetControl joins it.
    std::promise<void> release;
    ready = release.get_future();
    const auto initial = flightMap::departure(planet);
    auto camera = engine::camera::flightState(*initial->flight);
    planet.advance(1).value();
    flightMap::awaitStep(planet, 1);
    flightMap::until("the coverage worker did not start", [&] {
        planet.pumpLocalTerrain();
        return held.load();
    });
    const auto destination = planet.read().snapshot;
    const auto revision = engine::planetRun::describeRevision(*destination);
    const auto checkView = [&] {
        const auto frame = flightMap::submit(planet);
        const auto& local = *frame->localTerrain;
        require(local.flight && local.phase == LocalTerrainPhase::stale && local.snapshot == initial->snapshot &&
                    frame->status.snapshot == local.snapshot && local.flightTerrain == initial->flightTerrain &&
                    local.flightTerrain->revision == local.flight->revision &&
                    local.requestedRevision == revision.revision,
                "a pending flight mixed physical revisions");
        const auto& area = frame->viewport;
        const engine::camera::FlightViewport viewport{static_cast<unsigned>(area.x), static_cast<unsigned>(area.y),
                                                      static_cast<unsigned>(area.w), static_cast<unsigned>(area.h)};
        require(local.flight == engine::camera::projectFlight(camera, initial->flight->revision, viewport).value(),
                "terrain preparation froze or cropped the camera");
        const auto screen = readScreen(local, 0.5, 0.5);
        require(screen.at("selection").at("status") == "unavailable" &&
                    screen.at("collision").at("status") == "unavailable" && !planet.pick(0.5, 0.5) &&
                    !planet.localTerrain()->selection && !planet.localTerrain()->reading,
                "a ray pointing away from the loaded window selected a voxel");
    };
    planet.resizeViewport(800, 600, 1);
    const engine::camera::FlightMotion motion{
        .turnRightRadians = 0.025, .lookUpRadians = std::numbers::pi, .outward = 1, .elapsedSeconds = 0.0625};
    camera = engine::camera::moveFlight(camera, destination->reference.centerOfMassMeters, motion).value();
    planet.moveFlight(motion).value();
    checkView();
    planet.toggleMap().value();
    const auto map = flightMap::submit(planet);
    require(map->mapObserver && !map->localTerrain && map->mapObserver->originMeters == camera.eyeMeters &&
                map->mapObserver->direction == engine::camera::flightForward(camera),
            "map lost the displayed flight");
    planet.resizeViewport(1600, 600, 1);
    planet.toggleMap().value();
    planet.toggleMap().value();
    planet.toggleMap().value();
    checkView();
    release.set_value();
    flightMap::until("flight never reached the requested physical revision", [&] {
        const auto frame = flightMap::submit(planet);
        const auto& local = *frame->localTerrain;
        require(local.flight && engine::camera::flightState(*local.flight) == camera &&
                    local.snapshot == frame->status.snapshot && local.error.empty(),
                "late terrain rewound the flight");
        return local.phase == LocalTerrainPhase::ready && local.snapshot == destination &&
               local.flightTerrain->revision == revision;
    });
    planet.start({73, 0, 16, 0}).value();
    require(!planet.localTerrain() && !planet.mapActive() && !planet.flightActive() && !planet.toggleMap(),
            "replacement run retained the previous camera");
}
} // namespace derivean::application::test
