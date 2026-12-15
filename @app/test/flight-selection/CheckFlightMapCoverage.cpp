#include "CheckFlightMapReturn.hpp"
#include "FlightMapControls.hpp"
#include "FlightSelectionControls.hpp"
#include "camera/fn/FlightProjection.hpp"
#include "planet-run/fn/DescribeRevision.hpp"
#include "voxel-render/schema/FlightTerrain.hpp"

namespace derivean::application::test {
namespace {
void checkCoverage(bool alreadyPrepared) {
    using engine::test::require;
    flightMap::Gate admitted, latest;
    PlanetControl planet(render::prepareFlightTerrain,
                         [&](const auto& source, const auto* previous, std::stop_token stop) {
                             if (source.revision.time.step == 1) {
                                 admitted.hold(stop);
                             } else if (source.revision.time.step == 2) {
                                 latest.hold(stop);
                             }
                             return engine::terrainDetail::buildCoverage(source, previous, stop);
                         });
    const flightMap::ReleaseOnExit guard{admitted, latest};
    const auto initial = flightMap::departure(planet);
    if (alreadyPrepared) {
        planet.moveFlight({.speedDoublings = 1}).value();
    }
    planet.advance(1).value();
    flightMap::awaitStep(planet, 1);
    const auto intermediate = planet.read().snapshot;
    flightMap::until("the first physical commit was never admitted", [&] {
        planet.pumpLocalTerrain();
        return admitted.started();
    });
    if (alreadyPrepared) {
        admitted.release();
        flightMap::until("the newer native image was not completed before Tab", [&] {
            const auto frame = planet.prepare().value();
            return frame->status.snapshot == intermediate && frame->localTerrain->phase == LocalTerrainPhase::ready;
        });
        require(planet.presented()->localTerrain == initial && planet.localTerrain()->appearance,
                "the intermediate physical revision should be prepared but not submitted");
    }
    const auto boundary = engine::planetRun::describeRevision(*intermediate);
    planet.advance(1, boundary.runIdentity, boundary.revision).value();
    flightMap::awaitStep(planet, 2);
    const auto destination = planet.read().snapshot;
    const auto revision = engine::planetRun::describeRevision(*destination).revision;
    const auto roundTrip = [&](const auto& retained, flightMap::Gate& pending) {
        for (int attempt = 0; attempt < 2; ++attempt) {
            planet.toggleMap().value();
            require(!pending.cancelled(), "Tab cancelled the admitted physical revision at the same camera");
            require(flightMap::submit(planet)->mapObserver.has_value(), "missing map over the coverage job");
            planet.toggleMap().value();
            const auto frame = flightMap::submit(planet);
            const auto& local = frame->localTerrain;
            auto expected = *retained->flight;
            expected.speedMetersPerSecond = initial->flight->speedMetersPerSecond;
            require(!pending.cancelled() && local && local->phase == LocalTerrainPhase::stale &&
                        frame->status.snapshot == retained->snapshot && local->requestedRevision == revision &&
                        local->flight == expected && local->flightTerrain == retained->flightTerrain,
                    "the map discarded the admitted revision or replaced the last submitted camera");
        }
    };
    if (alreadyPrepared) {
        flightMap::until("waiting for the next physical revision", [&] {
            planet.pumpLocalTerrain();
            return latest.started();
        });
        const auto prepared = planet.localTerrain();
        require(prepared->snapshot == intermediate && prepared->flight->speedMetersPerSecond == 2048,
                "expected the intermediate revision at the unsubmitted wheel speed");
        roundTrip(prepared, latest);
    } else {
        roundTrip(initial, admitted);
        admitted.release();
        flightMap::until("an admitted physical revision was superseded before reaching the screen", [&] {
            const auto frame = flightMap::submit(planet);
            require(frame->status.snapshot == frame->localTerrain->snapshot && frame->localTerrain->error.empty(),
                    "invalid flight while the second commit was held");
            return latest.started() && frame->status.snapshot == intermediate && frame->localTerrain->appearance;
        });
        const auto accepted = planet.presented()->localTerrain;
        roundTrip(accepted, latest);
    }
    latest.release();
    flightMap::until("the latest physical revision did not settle after returning", [&] {
        const auto frame = flightMap::submit(planet);
        return frame->status.snapshot == destination && frame->localTerrain->phase == LocalTerrainPhase::ready;
    });
}

LocalTerrainControl::Snapshot flightSnapshot(std::uint64_t revision) {
    engine::test::terrainChecks::ControlPoints points;
    engine::test::terrainChecks::addBox(points, {-1, 1, 6370999}, {1, 2, 6371002});
    engine::test::terrainChecks::addBox(points, {-1, 512, 6370999}, {1, 514, 6371002});
    return snapshotFor(std::move(points), revision);
}

void checkWorkerReturn(bool abandonActive) {
    using engine::test::require;
    constexpr SDL_Rect viewport{0, 0, 1088, 724};
    const auto first = flightSnapshot(1);
    const auto intermediate = flightSnapshot(2);
    const auto latest = flightSnapshot(3);
    flightMap::Gate active, pending;
    LocalTerrainControl terrain(render::prepareFlightTerrain,
                                [&](const auto& source, const auto* previous, std::stop_token stop) {
                                    if (source.revision.revision == 2) {
                                        active.hold(stop);
                                    } else if (source.revision.revision == 3) {
                                        pending.hold(stop);
                                    }
                                    return engine::terrainDetail::buildCoverage(source, previous, stop);
                                });
    const flightMap::ReleaseOnExit guard{active, pending};
    terrain.enter({{0, 1, 6371001}, {0, 0, 1}, {}}, viewport, true).value();
    const engine::camera::FlightState original{{0, 0, 6371001}, {1, 0, 0}, {0, 0, 1}, 0, 1024};
    auto abandoned = original;
    abandoned.eyeMeters.coordinateZ += 64;
    auto destination = original;
    destination.eyeMeters.coordinateZ += 32;
    const auto initial = submit(terrain, first, viewport, original);
    terrain.pick(initial, engine::camera::cameraRay(*initial->flight, 0.5, 0.5).value()).value();
    const auto selected = submit(terrain, first, viewport, original);
    require(selected->selection && selected->reading, "missing submitted marker before holding the worker");
    flightMap::until("the coverage worker did not accept the second revision", [&] {
        terrain.update(intermediate, viewport, abandonActive ? abandoned : original);
        return active.started();
    });

    // The queued request and the running one can disagree in either direction at Tab.
    terrain.update(latest, viewport, abandonActive ? original : abandoned);
    terrain.restoreFlight(selected).value();
    terrain.update(latest, viewport, original);
    terrain.update(latest, viewport, destination);
    active.release();
    flightMap::until("coverage did not settle on the restored pose before preparing the final revision", [&] {
        terrain.update(latest, viewport, destination);
        const auto frame = terrain.frame();
        require(frame && frame->flight && frame->error.empty(), "missing restored flight while the worker was held");
        require(frame->flight->eyeMeters == original.eyeMeters,
                std::format("abandoned worker displayed eye Z = {} m, expected {} m",
                            frame->flight->eyeMeters.coordinateZ, original.eyeMeters.coordinateZ));
        if (abandonActive) {
            require(frame->snapshot == first && frame->terrain == selected->terrain && frame->selection &&
                        frame->selection->voxel == selected->selection->voxel,
                    "abandoned worker displaced the native marker");
            return pending.started() && active.cancelled();
        }
        require(!active.cancelled(), "the queued move cancelled a valid active job at the submitted camera");
        return pending.started() && frame->snapshot == intermediate;
    });
    pending.release();
    flightMap::until("the restored flight did not reach the final requested motion", [&] {
        terrain.update(latest, viewport, destination);
        const auto frame = terrain.frame();
        require(frame->error.empty() && frame->flight->eyeMeters != abandoned.eyeMeters,
                "abandoned camera escaped late");
        return frame->phase == LocalTerrainPhase::ready && frame->snapshot == latest &&
               frame->flight->eyeMeters == destination.eyeMeters;
    });
}
} // namespace

void checkFlightMapCoverage() {
    checkWorkerReturn(false);
    checkWorkerReturn(true);
    checkCoverage(true);
    checkCoverage(false);
}
} // namespace derivean::application::test
