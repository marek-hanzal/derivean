#include "terrain-stream/CheckFlightReturn.hpp"
#include "camera/fn/FlightMotion.hpp"
#include "camera/fn/FlightProjection.hpp"
#include "gravity/fn/Gravity.hpp"
#include "planet/service/LocalTerrainControl.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "terrain-detail/TerrainControls.hpp"
#include "terrain-stream/CheckFlightLight.hpp"
#include <atomic>
#include <chrono>
#include <format>
#include <thread>

namespace derivean::application::test {
namespace {
using namespace std::chrono_literals;
using engine::test::require;
using engine::test::terrainChecks::checked;
constexpr SDL_Rect original{0, 0, 1088, 724};
constexpr SDL_Rect resized{0, 0, 548, 524};

LocalTerrainControl::Snapshot controlSnapshot(std::uint64_t revision) {
    engine::test::voxelControl::ControlPoints points;
    engine::test::terrainChecks::addBox(points, {-1, 1, 6370999}, {1, 2, 6371002});
    engine::test::terrainChecks::addBox(points, {-1, 512, 6370999}, {1, 514, 6371002});
    const auto source = engine::test::terrainChecks::makeSource(std::move(points), revision);
    using Sample = engine::seededPlanet::Store::Sample;
    auto sample = std::make_shared<const Sample>(Sample{source.matter, source.revision.time, {}});
    auto gravity = checked(simulation::gravity::assembleGravityField(source.matter->fields)
                               .and_then(simulation::gravity::gravityMechanics));
    return std::make_shared<const engine::planetRun::Snapshot>(
        516, sample, engine::planetRun::MaterialColumn::States(source.material->begin(), source.material->end()),
        std::move(gravity), std::vector<std::size_t>(source.material->size()),
        checked(world::measureSurfaceReference(source.matter)));
}

enum class StepChange { paused, departure, returnToOrigin };

void checkReturn(StepChange change) {
    const auto initialSnapshot = controlSnapshot(1);
    const auto destination = change == StepChange::departure ? controlSnapshot(2) : initialSnapshot;
    const auto returned = change == StepChange::returnToOrigin ? controlSnapshot(2) : destination;
    auto snapshot = initialSnapshot;
    std::promise<void> blocked, release;
    auto started = blocked.get_future();
    auto released = release.get_future();
    std::atomic<bool> hold = false;
    bool heldExterior = false;
    LocalTerrainControl terrain([&](const auto&... arguments) {
        auto prepared = render::prepareFlightTerrain(arguments...);
        if (hold.exchange(false)) {
            heldExterior = prepared && !(*prepared)->native && !(*prepared)->regions.empty() &&
                           (*prepared)->revision == engine::planetRun::describeRevision(*destination);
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
    const auto until = [&](const char* stage, auto action) {
        const auto deadline = std::chrono::steady_clock::now() + 30s;
        while (!action()) {
            if (std::chrono::steady_clock::now() >= deadline) {
                const auto frame = terrain.frame();
                throw std::runtime_error(std::format(
                    "{} timeout at requested revision {}, displayed {} Z = {} m, native {}, tiles {}/{}", stage,
                    frame->requestedRevision, frame->flight->revision.revision, frame->focusMeters.coordinateZ,
                    frame->terrain != nullptr, frame->flightSurface ? frame->flightSurface->tiles.size() : 0,
                    frame->flightSurface ? frame->flightSurface->requestedCount : 0));
            }
            std::this_thread::sleep_for(1ms);
        }
    };
    until("initial flight", [&] {
        return update(original)->phase == LocalTerrainPhase::ready;
    });
    const auto initial = terrain.frame();
    require(initial->appearance && initial->flightTerrain && initial->flightTerrain->native == initial->appearance &&
                initial->lighting.irradianceWattsPerSquareMeter > 0,
            "the perspective frame omitted its native appearance or stellar light");
    terrain.pick(initial, checked(engine::camera::cameraRay(*initial->flight, 0.5, 0.5))).value();
    const auto selected = update(original);
    require(selected->selection && selected->reading, "missing initial flight selection");

    snapshot = destination;
    hold = true;
    camera = checked(engine::camera::moveFlight(camera, {}, {.outward = 1, .elapsedSeconds = 0.0625}));
    require(camera.eyeMeters.coordinateZ == 6371065, "unexpected flight destination");
    until("delayed destination", [&] {
        update(original);
        return started.wait_for(0s) == std::future_status::ready;
    });
    camera = checked(engine::camera::moveFlight(camera, {}, {.outward = -1, .elapsedSeconds = 0.0625}));
    update(original);
    snapshot = returned;
    update(original);
    const bool resize = change != StepChange::returnToOrigin;
    const auto viewport = resize ? resized : original;
    if (resize) {
        camera = checked(engine::camera::moveFlight(camera, {}, {.speedDoublings = -10}));
        update(original);
        update(viewport);
    }
    release.set_value();
    require(heldExterior, "the delayed view must contain a complete exterior without a native window");
    until("return flight", [&] {
        terrain.finishAppearance();
        const auto frame = update(viewport);
        require(frame->flight && frame->flight->eyeMeters == camera.eyeMeters,
                std::format("return from revision {} to {} displayed abandoned eye Z = {} m instead of {} m",
                            engine::planetRun::describeRevision(*destination).revision,
                            engine::planetRun::describeRevision(*returned).revision, frame->focusMeters.coordinateZ,
                            camera.eyeMeters.coordinateZ));
        checkFlightLight(*frame);
        require(std::cmp_equal(frame->flight->viewport.widthPixels, viewport.w) &&
                    std::cmp_equal(frame->flight->viewport.heightPixels, viewport.h) && frame->flightTerrain &&
                    frame->flightTerrain->revision == frame->flight->revision &&
                    frame->flightTerrain->native == frame->appearance,
                "return after resize mixed the viewport, appearance or committed revision");
        require(change != StepChange::paused || frame->flight->speedMetersPerSecond == 1,
                "a superseded flight changed the speed during pause");
        if (frame->snapshot == initialSnapshot) {
            require(frame->selection && frame->reading && frame->selection->voxel == selected->selection->voxel,
                    "a superseded flight lost the covered selection");
        }
        if (frame->phase != LocalTerrainPhase::ready) {
            return false;
        }
        require(frame->snapshot == returned && frame->flight->speedMetersPerSecond == camera.speedMetersPerSecond &&
                    frame->terrain && frame->appearance,
                "the covered return did not settle on the new physical step and speed");
        return true;
    });
}
} // namespace

void checkFlightReturn() {
    for (const auto change : {StepChange::paused, StepChange::returnToOrigin, StepChange::departure}) {
        checkReturn(change);
    }
}
} // namespace derivean::application::test
