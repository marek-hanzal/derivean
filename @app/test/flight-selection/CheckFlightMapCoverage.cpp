#include "CheckFlightMapReturn.hpp"
#include "FlightMapControls.hpp"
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
} // namespace

void checkFlightMapCoverage() {
    checkCoverage(true);
    checkCoverage(false);
}
} // namespace derivean::application::test
