#include "terrain-stream/CheckFlightPublication.hpp"
#include "calculation-acceptance/Expect.hpp"
#include "planet-run/fn/DescribeRevision.hpp"
#include "planet/service/LocalTerrainControl.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include "voxel-control/IronMatter.hpp"
#include <chrono>
#include <thread>

namespace derivean::application::test {
namespace {
using namespace std::chrono_literals;
using engine::test::require;
namespace control = engine::test::voxelControl;
constexpr SDL_Rect viewport{4, 5, 1440, 900};

LocalTerrainControl::Snapshot sample() {
    auto points = control::slope();
    control::assignIron(points, 1000);
    const auto matter = control::commit(points);
    const auto column = control::ironColumn(matter);
    using Sample = engine::seededPlanet::Store::Sample;
    auto committed =
        std::make_shared<const Sample>(Sample{matter, simulation::time::deepTimeBoundary(0, 8).value(), {}});
    return std::make_shared<const engine::planetRun::Snapshot>(
        516, std::move(committed), engine::planetRun::MaterialColumn::States(column->begin(), column->end()),
        simulation::gravity::GravityMechanics{}, std::vector<std::size_t>(points.size()), world::SurfaceReference{});
}

LocalTerrainControl::Frame settle(LocalTerrainControl& terrain, const LocalTerrainControl::Snapshot& snapshot,
                                  const engine::camera::FlightState& camera) {
    const auto limit = std::chrono::steady_clock::now() + 10s;
    for (;;) {
        terrain.update(snapshot, viewport, camera);
        const auto frame = terrain.frame();
        require(frame && frame->error.empty(), frame ? frame->error : "missing flight terrain publication");
        if (frame->phase == LocalTerrainPhase::ready) {
            require(frame->flight && !frame->projection && frame->terrain && frame->terrain->collision &&
                        frame->appearance &&
                        frame->flight->revision == engine::planetRun::describeRevision(*frame->snapshot) &&
                        frame->snapshot == snapshot && frame->terrain->source.revision == frame->flight->revision &&
                        frame->flight->eyeMeters == camera.eyeMeters,
                    "published flight terrain mixes revisions or camera modes");
            return frame;
        }
        require(std::chrono::steady_clock::now() < limit, "flight terrain did not settle");
        std::this_thread::sleep_for(1ms);
    }
}
} // namespace

void checkFlightPublication() {
    const auto snapshot = sample();
    LocalTerrainControl terrain;
    const auto entered = terrain.enter({{0, 0, 1}, {0, 0, 1}, {}}, viewport, true);
    require(entered.has_value(), entered ? "" : entered.error());
    engine::camera::FlightState camera{{0, -1, 1}, {1, 0, 0}, {0, 0, 1}};
    const auto first = settle(terrain, snapshot, camera);
    camera.eyeMeters.coordinateX += 0.125;
    terrain.update(snapshot, viewport, camera);
    const auto moved = terrain.frame();
    require(moved && moved->flight && moved->flight->eyeMeters == camera.eyeMeters &&
                moved->terrain == first->terrain && moved->appearance == first->appearance &&
                moved->flight->viewport == engine::camera::FlightViewport{4, 5, 1440, 900},
            "motion within native coverage rebuilt products or retained the previous camera");
    camera.eyeMeters.coordinateX += 10;
    constexpr SDL_Rect smaller{2, 3, 640, 480};
    terrain.update(snapshot, smaller, camera);
    auto retained = *moved->flight;
    retained.viewport = {2, 3, 640, 480};
    const auto waiting = terrain.frame();
    require(waiting && waiting->phase == LocalTerrainPhase::stale && waiting->flight == retained &&
                waiting->terrain == moved->terrain && waiting->appearance == moved->appearance &&
                waiting->snapshot == moved->snapshot,
            "flight fallback after a 10 m jump and resize must use the covered eye and viewport (2,3,640,480)");
    const auto arrived = settle(terrain, snapshot, camera);
    require(arrived->terrain != first->terrain && arrived->appearance != first->appearance,
            "new native viewport retained the old region products");
    terrain.reset();
    require(!terrain.frame(), "reset retained an earlier flight frame");
}
} // namespace derivean::application::test
