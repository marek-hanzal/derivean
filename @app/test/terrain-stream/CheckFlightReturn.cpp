#include "terrain-stream/CheckFlightReturn.hpp"
#include "camera/fn/FlightMotion.hpp"
#include "camera/fn/FlightProjection.hpp"
#include "gravity/fn/Gravity.hpp"
#include "planet/service/LocalTerrainControl.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "terrain-detail/TerrainControls.hpp"
#include <atomic>
#include <chrono>
#include <thread>

namespace derivean::application::test {
namespace {
using namespace std::chrono_literals;
using engine::test::require;
using engine::test::terrainChecks::checked;
constexpr SDL_Rect original{0, 0, 1088, 724};
constexpr SDL_Rect resized{0, 0, 548, 524};

LocalTerrainControl::Snapshot controlSnapshot() {
    engine::test::voxelControl::ControlPoints points;
    engine::test::terrainChecks::addBox(points, {-1, 1, 6370999}, {1, 2, 6371002});
    engine::test::terrainChecks::addBox(points, {-1, 512, 6370999}, {1, 514, 6371002});
    const auto source = engine::test::terrainChecks::makeSource(std::move(points), 1);
    using Sample = engine::seededPlanet::Store::Sample;
    auto sample = std::make_shared<const Sample>(Sample{source.matter, source.revision.time, {}});
    auto gravity = checked(simulation::gravity::assembleGravityField(source.matter->fields)
                               .and_then(simulation::gravity::gravityMechanics));
    return std::make_shared<const engine::planetRun::Snapshot>(
        516, sample, engine::planetRun::MaterialColumn::States(source.material->begin(), source.material->end()),
        std::move(gravity), std::vector<std::size_t>(source.material->size()),
        checked(world::measureSurfaceReference(source.matter)));
}

template <class Action> void until(Action action) {
    const auto deadline = std::chrono::steady_clock::now() + 10s;
    while (!action()) {
        require(std::chrono::steady_clock::now() < deadline, "timed out waiting for a controlled flight publication");
        std::this_thread::sleep_for(1ms);
    }
}
} // namespace

void checkFlightReturn() {
    const auto snapshot = controlSnapshot();
    std::promise<void> blocked, release;
    auto started = blocked.get_future();
    auto released = release.get_future();
    std::atomic<bool> hold = false;
    bool heldExterior = false;
    LocalTerrainControl terrain([&](const auto&... arguments) {
        auto prepared = render::prepareFlightTerrain(arguments...);
        if (hold.exchange(false)) {
            heldExterior = prepared && !(*prepared)->native && !(*prepared)->regions.empty();
            blocked.set_value();
            released.wait_for(10s);
        }
        return prepared;
    });
    terrain.enter({{0, 1, 6371001}, {0, 0, 1}, {}}, original, true).value();
    engine::camera::FlightState camera{{0, 0, 6371001}, {1, 0, 0}, {0, 0, 1}, 0, 1024};
    const auto update = [&](SDL_Rect viewport) {
        terrain.update(snapshot, viewport, camera);
        const auto frame = terrain.frame();
        require(frame && frame->error.empty(), frame ? frame->error : "missing return frame");
        return frame;
    };
    until([&] {
        return update(original)->phase == LocalTerrainPhase::ready;
    });
    const auto initial = terrain.frame();
    require(initial->appearance && initial->flightTerrain && initial->flightTerrain->native == initial->appearance &&
                initial->lighting.irradianceWattsPerSquareMeter > 0,
            "the perspective frame omitted its native appearance or stellar light");
    terrain.pick(initial, checked(engine::camera::cameraRay(*initial->flight, 0.5, 0.5))).value();
    const auto selected = update(original);
    require(selected->selection && selected->reading, "missing initial flight selection");

    hold = true;
    camera = checked(engine::camera::moveFlight(camera, {}, {.outward = 1, .elapsedSeconds = 0.0625}));
    require(camera.eyeMeters.coordinateZ == 6371065, "unexpected flight destination");
    until([&] {
        update(original);
        return started.wait_for(0s) == std::future_status::ready;
    });
    camera = checked(engine::camera::moveFlight(camera, {}, {.outward = -1, .elapsedSeconds = 0.0625}));
    update(original);
    camera = checked(engine::camera::moveFlight(camera, {}, {.speedDoublings = -10}));
    update(original);
    update(resized);
    release.set_value();
    require(heldExterior, "the delayed view must contain a complete exterior without a native window");
    until([&] {
        terrain.finishAppearance();
        const auto frame = update(resized);
        require(frame->flight && frame->flight->eyeMeters == camera.eyeMeters &&
                    frame->flight->speedMetersPerSecond == 1 && frame->flight->viewport.widthPixels == 548 &&
                    frame->flight->viewport.heightPixels == 524 && frame->selection && frame->reading &&
                    frame->selection->voxel == selected->selection->voxel,
                "a completed superseded flight displaced the covered return or its selection");
        return frame->phase == LocalTerrainPhase::ready;
    });
}
} // namespace derivean::application::test
