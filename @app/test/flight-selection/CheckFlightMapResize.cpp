#include "CheckFlightMapReturn.hpp"
#include "FlightMapControls.hpp"
#include "voxel-render/schema/FlightTerrain.hpp"
#include <atomic>
#include <format>

namespace derivean::application::test {
namespace {
using engine::test::require;

enum class Completion { prepared, duringMap, afterReturn };

void resizeBeforeMap(Completion completion) {
    const bool delayed = completion != Completion::prepared;
    flightMap::Gate resized, physical;
    std::atomic<bool> hold = false;
    PlanetControl planet(
        [&](const auto&... arguments) {
            auto prepared = render::prepareFlightTerrain(arguments...);
            if (hold.exchange(false)) {
                resized.hold();
            }
            return prepared;
        },
        [&](const auto& source, const auto* previous, std::stop_token stop) {
            if (source.revision.time.step == 1) {
                physical.hold(stop);
            }
            return engine::terrainDetail::buildCoverage(source, previous, stop);
        });
    const flightMap::ReleaseOnExit guard{resized, physical};
    const auto initial = flightMap::departure(planet);
    hold = delayed;
    planet.resizeViewport(320, 900, 1);
    flightMap::until("smaller unsubmitted viewport did not reach the flight builder", [&] {
        const auto frame = planet.prepare().value();
        require(planet.presented()->localTerrain == initial, "resizing changed the visible flight");
        if (frame->localTerrain->phase == LocalTerrainPhase::ready) {
            require(!delayed, "the resized flight reused its original appearance");
            return frame->localTerrain->flight->viewport.widthPixels == 320;
        }
        return delayed && resized.started();
    });
    planet.toggleMap().value();
    const auto map = flightMap::submit(planet);
    require(map->mapObserver && map->mapObserver->originMeters == initial->flight->eyeMeters &&
                map->mapObserver->direction == initial->flight->forward && !map->localTerrain,
            "map lost the observer from the submitted flight");
    if (completion == Completion::duringMap) {
        resized.release();
    }
    planet.advance(1).value();
    flightMap::awaitStep(planet, 1);
    planet.pumpLocalTerrain();
    planet.resizeViewport(1088, 900, 1);
    planet.toggleMap().value();
    const auto verify = [&](const PlanetControl::Frame& frame) {
        const auto& local = *frame->localTerrain;
        require(local.phase == LocalTerrainPhase::stale && local.snapshot == initial->snapshot && local.flight &&
                    local.flight == initial->flight && local.flightTerrain == initial->flightTerrain &&
                    local.appearance == initial->appearance && local.terrain == initial->terrain && local.selection &&
                    local.selection->voxel == initial->selection->voxel && local.reading &&
                    local.reading->positionMeters == initial->reading->positionMeters,
                std::format("completion {} map return vertical tangent {} instead of {}, native {}, same geometry {}",
                            static_cast<int>(completion), local.flight ? local.flight->tangentHalfVertical : 0,
                            initial->flight->tangentHalfVertical, bool(local.appearance),
                            local.flightTerrain == initial->flightTerrain));
    };
    verify(flightMap::submit(planet));
    resized.release();
    flightMap::until("next revision was not admitted after resize", [&] {
        verify(flightMap::submit(planet));
        return physical.started();
    });
    physical.release();
    flightMap::until("no complete flight on the requested revision after resize", [&] {
        const auto frame = flightMap::submit(planet);
        if (frame->status.snapshot == initial->snapshot) {
            verify(frame);
            return false;
        }
        return frame->status.snapshot == planet.read().snapshot &&
               frame->localTerrain->phase == LocalTerrainPhase::ready;
    });
}
} // namespace

void checkFlightMapResize() {
    resizeBeforeMap(Completion::duringMap);
    resizeBeforeMap(Completion::prepared);
    resizeBeforeMap(Completion::afterReturn);
}
} // namespace derivean::application::test
