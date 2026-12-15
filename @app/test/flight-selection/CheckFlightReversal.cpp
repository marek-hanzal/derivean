#include "CheckFlightMapReturn.hpp"
#include "FlightMapControls.hpp"
#include "FlightSelectionControls.hpp"
#include "camera/fn/FlightMotion.hpp"
#include "camera/fn/FlightProjection.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <atomic>
#include <cmath>
#include <cstdio>
#include <format>

namespace derivean::application::test {
namespace {
using engine::test::require;

struct Reversal {
    flightMap::Gate outward, returning;
    std::weak_ptr<const render::FlightTerrain> pending;
    std::atomic<bool> pauseOutward = false;
    std::atomic<bool> pauseReturn = false;

    auto operator()(const auto&... arguments) {
        const bool reversed = pauseReturn.exchange(false);
        auto result = render::prepareFlightTerrain(arguments...);
        if (pauseOutward.exchange(false)) {
            if (result) {
                pending = *result;
            }
            outward.hold();
        } else if (reversed) {
            returning.hold();
        }
        return result;
    }
};

void reverseMotion(bool prepared, bool replacePick) {
    Reversal control;
    PlanetControl planet(std::ref(control));
    const flightMap::ReleaseOnExit guard{control.outward, control.returning};
    const auto initial = flightMap::departure(planet);
    const auto camera = engine::camera::flightState(*initial->flight);
    const auto center = initial->snapshot->reference.centerOfMassMeters;
    constexpr engine::camera::FlightMotion climb{.outward = 1, .elapsedSeconds = 0.0625};
    constexpr engine::camera::FlightMotion descent{.outward = -1, .elapsedSeconds = 0.0625};
    const auto away = engine::camera::moveFlight(camera, center, climb).value();
    const auto back = engine::camera::moveFlight(away, center, descent).value();
    control.pauseOutward = !prepared;
    planet.moveFlight(climb).value();
    flightMap::until("the climb was not prepared", [&] {
        const auto frame = planet.prepare().value();
        require(planet.presented()->localTerrain == initial, "the climb should not have reached the screen");
        return prepared ? frame->localTerrain->flight->eyeMeters == away.eyeMeters : control.outward.started();
    });
    require(prepared || !control.pending.expired(), "missing held climb appearance");
    auto expected = initial;
    if (replacePick) {
        planet.pickPixel(652, 426).value();
        expected = planet.localTerrain();
        require(expected && expected->snapshot == initial->snapshot && expected->terrain == initial->terrain &&
                    expected->selection && expected->selection->voxel != initial->selection->voxel &&
                    expected->reading && expected->reading->positionMeters != initial->reading->positionMeters &&
                    planet.presented()->localTerrain == initial,
                "missing replacement click on the submitted flight");
    }
    control.pauseReturn = true;
    planet.moveFlight(descent).value();
    unsigned iteration = 0;
    const auto check = [&] {
        ++iteration;
        const auto frame = flightMap::submit(planet);
        const auto& local = *frame->localTerrain;
        require(local.flight.has_value(), "missing restored flight");
        require((local.flight->eyeMeters == camera.eyeMeters || local.flight->eyeMeters == back.eyeMeters) &&
                    local.flight->forward == initial->flight->forward,
                std::format("unsubmitted climb appeared on reversal, prepared {}, eye X {} m instead of {} m", prepared,
                            local.flight->eyeMeters.coordinateX, camera.eyeMeters.coordinateX));
        require(local.snapshot == initial->snapshot && local.appearance && local.selection &&
                    local.selection->voxel == expected->selection->voxel && local.reading &&
                    local.reading->positionMeters == expected->reading->positionMeters && frame->selection &&
                    frame->selection->positionMeters == expected->reading->positionMeters,
                std::format("reversal lost selection, prepared {}, replaced {}, submission {}, phase {}, same snapshot "
                            "{}, native {}, error {}",
                            prepared, replacePick, iteration, static_cast<int>(local.phase),
                            local.snapshot == initial->snapshot, bool(local.appearance), local.error));
        return local.phase == LocalTerrainPhase::ready && local.flight->eyeMeters == back.eyeMeters;
    };
    check();
    control.outward.release();
    flightMap::until("the restored camera neither reused nor rebuilt the original window", [&] {
        return (check() || control.returning.started()) && control.pending.expired();
    });
    control.returning.release();
    flightMap::until("the restored native flight did not settle", check);
    if (replacePick && prepared) {
        planet.advance(1).value();
        flightMap::awaitStep(planet, 1);
        const auto destination = planet.read().snapshot;
        flightMap::until("the next revision did not settle after the replacement click", [&] {
            const auto frame = flightMap::submit(planet);
            if (frame->status.snapshot == initial->snapshot) {
                return false;
            }
            require(frame->status.snapshot == destination && frame->localTerrain->snapshot == destination &&
                        !frame->localTerrain->selection && !frame->localTerrain->reading && !frame->selection,
                    "the restored pick crossed into another physical snapshot");
            return frame->localTerrain->phase == LocalTerrainPhase::ready;
        });
        const auto& before = initial->selection->voxel;
        const auto& after = expected->selection->voxel;
        std::puts(
            std::format("pixel (652,426) step {} revision {} voxel ({},{},{}) -> ({},{},{}), step {} revision {} clear",
                        initial->flight->revision.time.step, initial->flight->revision.revision, before.coordinateX,
                        before.coordinateY, before.coordinateZ, after.coordinateX, after.coordinateY, after.coordinateZ,
                        destination->sample->time.step, destination->sample->matter->fields->revision)
                .c_str());
    }
}

void reverseRegion(bool prepared, double coordinateY, unsigned spacings) {
    constexpr SDL_Rect viewport{0, 0, 1088, 724};
    engine::test::terrainChecks::ControlPoints points;
    engine::test::terrainChecks::addBox(points, {-1, 1, 6370999}, {1, 2, 6371002});
    engine::test::terrainChecks::addBox(points, {-1, 512, 6370999}, {1, 514, 6371002});
    const auto snapshot = snapshotFor(std::move(points), 1);
    Reversal control;
    LocalTerrainControl terrain(std::ref(control));
    const flightMap::ReleaseOnExit guard{control.outward, control.returning};
    terrain.enter({{0, 1, 6371001}, {0, 0, 1}, {}}, viewport, true).value();
    const bool boundary = spacings != 0;
    const world::Vector3Double eye{0, coordinateY, boundary ? 6371000. : 6371001.};
    const auto outward = boundary ? world::normalizeVector(eye) : world::Vector3Double{0, 0, 1};
    const engine::camera::FlightState original{eye, {1, 0, 0}, outward, 0, 1024};
    const auto initial = submit(terrain, snapshot, viewport, original);
    terrain.pick(initial, engine::camera::cameraRay(*initial->flight, 0.5, 0.5).value()).value();
    const auto selected = submit(terrain, snapshot, viewport, original);
    const auto away = engine::camera::moveFlight(original, {}, {.outward = 1, .elapsedSeconds = 0.0625}).value();
    const auto back = engine::camera::moveFlight(away, {}, {.outward = -1, .elapsedSeconds = 0.0625}).value();
    if (boundary) {
        double expected = eye.coordinateZ;
        for (unsigned index = 0; index < spacings; ++index) {
            expected = std::nextafter(expected, 0.);
        }
        require(back.eyeMeters.coordinateZ == expected,
                std::format("radial return from Y {} m expected Z {} m, got {} m", coordinateY, expected,
                            back.eyeMeters.coordinateZ));
    } else {
        require(back.eyeMeters == eye, "axial return should be exact");
    }
    control.pauseOutward = !prepared;
    flightMap::until("missing unsubmitted ascent", [&] {
        terrain.update(snapshot, viewport, away, selected);
        return prepared ? terrain.frame()->phase == LocalTerrainPhase::ready &&
                              terrain.frame()->flight->eyeMeters == away.eyeMeters
                        : control.outward.started();
    });
    require(prepared || !control.pending.expired(), "missing held climb appearance");
    control.pauseReturn = true;
    const auto check = [&] {
        terrain.update(snapshot, viewport, back, selected);
        const auto frame = terrain.frame();
        require(frame && frame->flight && frame->error.empty(), "missing return pose");
        const auto displayed = frame->flight->eyeMeters;
        require(displayed == eye || displayed == back.eyeMeters,
                std::format("unsubmitted reversal, prepared {}, eye Z {} instead of {} or {}", prepared,
                            displayed.coordinateZ, eye.coordinateZ, back.eyeMeters.coordinateZ));
        if (displayed == eye) {
            require(frame->selection && frame->selection->voxel == selected->selection->voxel && frame->reading &&
                        frame->reading->positionMeters == selected->reading->positionMeters,
                    "the last submitted position lost its marker");
        }
        return frame->phase == LocalTerrainPhase::ready && displayed == back.eyeMeters;
    };
    check();
    require(terrain.frame()->flight->eyeMeters == eye && terrain.frame()->terrain == selected->terrain,
            "the first return must use the exact submitted eye and geometry");
    control.outward.release();
    flightMap::until("missing native restoration", [&] {
        return (check() || control.returning.started()) && control.pending.expired();
    });
    control.returning.release();
    flightMap::until("the restored native flight did not settle", check);
}
} // namespace

void checkFlightReversal() {
    for (const bool prepared : {false, true}) {
        reverseMotion(prepared, true);
        reverseMotion(prepared, false);
        reverseRegion(prepared, 0, 0);
        reverseRegion(prepared, 0.5625, 1);
        reverseRegion(prepared, 0.21875, 2);
        reverseRegion(prepared, -1.5, 3);
    }
}
} // namespace derivean::application::test
