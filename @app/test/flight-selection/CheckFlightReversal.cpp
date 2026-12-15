#include "CheckFlightMapReturn.hpp"
#include "FlightMapControls.hpp"
#include "FlightSelectionControls.hpp"
#include "camera/fn/FlightMotion.hpp"
#include "camera/fn/FlightProjection.hpp"
#include <atomic>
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

void reverseMotion(bool prepared) {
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
        require(
            local.snapshot == initial->snapshot && local.appearance && local.selection &&
                local.selection->voxel == initial->selection->voxel && local.reading &&
                local.reading->positionMeters == initial->reading->positionMeters,
            std::format(
                "reversal lost selection, prepared {}, submission {}, phase {}, same snapshot {}, native {}, error {}",
                prepared, iteration, static_cast<int>(local.phase), local.snapshot == initial->snapshot,
                bool(local.appearance), local.error));
        return local.phase == LocalTerrainPhase::ready && local.flight->eyeMeters == back.eyeMeters;
    };
    check();
    control.outward.release();
    flightMap::until("the restored camera neither reused nor rebuilt the original window", [&] {
        return (check() || control.returning.started()) && control.pending.expired();
    });
    control.returning.release();
    flightMap::until("the restored native flight did not settle", check);
}

void exactReversal(bool prepared) {
    constexpr SDL_Rect viewport{0, 0, 1088, 724};
    engine::test::terrainChecks::ControlPoints points;
    engine::test::terrainChecks::addBox(points, {-1, 1, 6370999}, {1, 2, 6371002});
    engine::test::terrainChecks::addBox(points, {-1, 512, 6370999}, {1, 514, 6371002});
    const auto snapshot = snapshotFor(std::move(points), 1);
    Reversal control;
    LocalTerrainControl terrain(std::ref(control));
    const flightMap::ReleaseOnExit guard{control.outward, control.returning};
    terrain.enter({{0, 1, 6371001}, {0, 0, 1}, {}}, viewport, true).value();
    const engine::camera::FlightState original{{0, 0, 6371001}, {1, 0, 0}, {0, 0, 1}, 0, 1024};
    const auto initial = submit(terrain, snapshot, viewport, original);
    terrain.pick(initial, engine::camera::cameraRay(*initial->flight, 0.5, 0.5).value()).value();
    const auto selected = submit(terrain, snapshot, viewport, original);
    auto away = original;
    away.eyeMeters.coordinateZ += 64;
    control.pauseOutward = !prepared;
    flightMap::until("missing unsubmitted ascent", [&] {
        terrain.update(snapshot, viewport, away, selected);
        return prepared ? terrain.frame()->flight->eyeMeters == away.eyeMeters : control.outward.started();
    });
    require(prepared || !control.pending.expired(), "missing held climb appearance");
    control.pauseReturn = true;
    const auto check = [&] {
        terrain.update(snapshot, viewport, original, selected);
        const auto frame = terrain.frame();
        require(frame && frame->flight && frame->error.empty(), "missing return pose");
        require(frame->flight->eyeMeters == original.eyeMeters && frame->selection &&
                    frame->selection->voxel == selected->selection->voxel && frame->reading &&
                    frame->reading->positionMeters == selected->reading->positionMeters,
                std::format("unsubmitted reversal, prepared {}, eye Z {} instead of {}", prepared,
                            frame->flight->eyeMeters.coordinateZ, original.eyeMeters.coordinateZ));
        return frame->phase == LocalTerrainPhase::ready;
    };
    check();
    control.outward.release();
    flightMap::until("missing native restoration", [&] {
        return (check() || control.returning.started()) && control.pending.expired();
    });
    control.returning.release();
    flightMap::until("the restored native flight did not settle", check);
}
} // namespace

void checkFlightReversal() {
    reverseMotion(true);
    reverseMotion(false);
    exactReversal(true);
    exactReversal(false);
}
} // namespace derivean::application::test
