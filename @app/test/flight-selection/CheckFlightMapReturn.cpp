#include "FlightMapControls.hpp"
#include "FlightSelectionControls.hpp"
#include "camera/fn/FlightMotion.hpp"
#include "camera/fn/FlightProjection.hpp"
#include "planet-run/fn/DescribeRevision.hpp"
#include "planet/map/fn/MapSurfaceTarget.hpp"
#include "voxel-render/schema/FlightTerrain.hpp"
#include <atomic>
#include <future>
#include <numbers>

namespace derivean::application::test {
void checkFlightMapArrival() {
    using engine::test::require;
    PlanetControl planet;
    const auto departure = flightMap::departure(planet);
    planet.toggleMap().value();
    flightMap::submit(planet);
    planet.pick(0.52, 0.5).value();
    const auto original = flightMap::submit(planet);
    planet.showInspector(!planet.inspectorVisible());
    require(!planet.requestSurfaceFlight() && !planet.surfaceFlight() && planet.presented() == original.get(),
            "Fly here accepted a changed inspector layout before submission");
    const auto map = flightMap::submit(planet);
    const auto target = requestMapSurfaceTarget(*map, planet.read()).value();
    const auto prepare = [&] {
        const auto candidate = flightMap::prepareArrival(planet);
        require(planet.mapActive() && planet.presented() == map.get() && !planet.localTerrain() &&
                    planet.surfaceFlight()->target.crossing.positionMeters == target.positionMeters,
                "Preparation installed an unsubmitted map target");
        return candidate;
    };
    const auto interrupted = prepare();
    planet.setSection(0).value();
    require(planet.mapActive() && planet.view().section && !planet.surfaceFlight()->source &&
                !planet.publish(interrupted),
            "Opening a section left the old globe destination active");
    require(!planet.requestSurfaceFlight(), "The displayed globe revived a target after opening a section");
    planet.setView(map->view).value();
    planet.pick(0.48, 0.5).value();
    require(!planet.requestSurfaceFlight(), "A queued map pick still admitted the previous marker");
    planet.setView(map->view).value();

    const auto replaced = prepare();
    const auto arrival = prepare();
    require(!planet.publish(replaced) &&
                !planet.publish(arrival, true,
                                [](bool) {
                                    return false;
                                }) &&
                planet.presented() == map.get() && planet.mapActive(),
            "A superseded or unsubmitted target moved the camera");

    // Force a physical commit after authorization, at the same boundary as the real swapchain submission.
    const auto number = planet.publish(arrival, true, [&](bool accepted) {
        require(accepted, "Map target rejected before submission");
        planet.advance(1).value();
        flightMap::awaitStep(planet, 1);
        return true;
    });
    require(number && planet.presented() == arrival.get() && planet.flightActive() && !planet.mapActive() &&
                !planet.inspectorVisible() && !arrival->inspectorVisible &&
                arrival->localTerrain->flight->viewport == engine::camera::FlightViewport{0, 0, 1088, 900} &&
                planet.localTerrain() == arrival->localTerrain && arrival->status.snapshot == departure->snapshot &&
                planet.read().snapshot != departure->snapshot && !planet.surfaceFlight()->source,
            "A later commit separated an already submitted map arrival from its camera");
    planet.pumpLocalTerrain();
    require(planet.localTerrain()->flight->eyeMeters == arrival->localTerrain->flight->eyeMeters,
            "Adopting the next revision rewound the submitted eye");
}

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
