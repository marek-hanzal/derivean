#include "CheckFlightMapReturn.hpp"
#include "FlightMapControls.hpp"
#include "FlightSelectionControls.hpp"
#include "camera/fn/FlightProjection.hpp"
#include "planet-run/fn/DescribeRevision.hpp"
#include "voxel-render/schema/FlightTerrain.hpp"
#include <atomic>
#include <format>

namespace derivean::application::test {
namespace {
using engine::test::require;

void checkRestoredCrop(bool widening) {
    const auto sample = [](std::uint64_t revision) {
        engine::test::terrainChecks::ControlPoints points;
        engine::test::terrainChecks::addBox(points, {-1, 1, 6370999}, {1, 2, 6371002});
        return snapshotFor(std::move(points), revision);
    };
    flightMap::Gate held, unused;
    LocalTerrainControl terrain(render::prepareFlightTerrain,
                                [&](const auto& source, const auto* previous, std::stop_token stop) {
                                    if (source.revision.revision == 2) {
                                        held.hold(stop);
                                    }
                                    return engine::terrainDetail::buildCoverage(source, previous, stop);
                                });
    const flightMap::ReleaseOnExit guard{held, unused};
    const SDL_Rect original{0, 0, widening ? 800 : 1600, 600};
    const SDL_Rect resized{0, 0, widening ? 1600 : 800, 600};
    const auto first = sample(1), next = sample(2);
    terrain.enter({{0, 1, 6371001}, {0, 0, 1}, {}}, original, true).value();
    const engine::camera::FlightState pose{{0, 0, 6371001}, {1, 0, 0}, {0, 0, 1}, 0, 1024};
    const auto initial = submit(terrain, first, original, pose);
    terrain.pick(initial, engine::camera::cameraRay(*initial->flight, 0.5, 0.5).value()).value();
    const auto selected = submit(terrain, first, original, pose);
    const auto verify = [&](const auto& frame, double ratio) {
        require(frame && frame->snapshot == first && frame->terrain == selected->terrain && frame->flight &&
                    frame->selection && frame->selection->voxel == selected->selection->voxel && frame->reading &&
                    frame->reading->positionMeters == selected->reading->positionMeters,
                "lost the source window while cropping");
        engine::test::compare(frame->flight->tangentHalfVertical / selected->flight->tangentHalfVertical, ratio,
                              "restored vertical tangent over original", 1e-14);
    };
    flightMap::until("missing delayed coverage while cropping", [&] {
        terrain.update(next, resized, pose, selected);
        return held.started();
    });
    const auto cropped = terrain.frame();
    verify(cropped, widening ? 0.5 : 1.);
    auto away = pose;
    away.eyeMeters.coordinateZ += 64;
    terrain.update(next, resized, away, cropped);
    terrain.update(next, resized, pose, cropped);
    verify(terrain.frame(), widening ? 0.5 : 1.);
    terrain.update(next, {0, 0, widening ? 1000 : 1200, 600}, pose, cropped);
    verify(terrain.frame(), widening ? 0.8 : 1.);
    terrain.update(next, original, pose, cropped);
    verify(terrain.frame(), 1.);
    held.release();
    require(submit(terrain, next, original, pose)->snapshot == next, "the uncropped window did not finish");
}

void checkNewVisit() {
    PlanetControl planet;
    const auto first = flightMap::departure(planet);
    planet.leaveLocalTerrain();
    require(!planet.presented(), "leaving kept a submitted flight");
    planet.enterFlight().value();
    planet.moveFlight({.speedDoublings = 10}).value();
    planet.moveFlight({.outward = 1, .elapsedSeconds = 0.0625}).value();
    planet.moveFlight({.outward = -1, .elapsedSeconds = 0.0625}).value();
    flightMap::until("the new visit did not settle", [&] {
        const auto frame = planet.prepare().value();
        const auto& local = *frame->localTerrain;
        require(!planet.presented() && first->snapshot == local.snapshot &&
                    first->selectionIdentity != local.selectionIdentity && local.error.empty() && !local.selection &&
                    !local.reading,
                "re-entry reused the previous visit");
        return local.phase == LocalTerrainPhase::ready;
    });
}

enum class Completion {
    prepared,
    duringMap,
    afterReturn,
    intermediateRevision,
    intermediateMotion,
    preparedIntermediate
};

void resizeBeforeMap(Completion completion, unsigned width = 320, unsigned height = 900) {
    const bool preparedIntermediate = completion == Completion::preparedIntermediate;
    const bool delayed = completion != Completion::prepared && !preparedIntermediate;
    const bool intermediate = preparedIntermediate || completion == Completion::intermediateRevision ||
                              completion == Completion::intermediateMotion;
    const std::uint64_t lastStep = intermediate ? 2 : 1;
    flightMap::Gate resized, physical;
    std::weak_ptr<const render::FlightTerrain> pendingAppearance;
    std::atomic<bool> hold = false;
    PlanetControl planet(
        [&](const auto&... arguments) {
            auto prepared = render::prepareFlightTerrain(arguments...);
            if (hold.exchange(false)) {
                if (prepared) {
                    pendingAppearance = *prepared;
                }
                resized.hold();
            }
            return prepared;
        },
        [&](const auto& source, const auto* previous, std::stop_token stop) {
            if (source.revision.time.step == lastStep) {
                physical.hold(stop);
            }
            return engine::terrainDetail::buildCoverage(source, previous, stop);
        });
    const flightMap::ReleaseOnExit guard{resized, physical};
    const auto initial = flightMap::departure(planet);
    if (intermediate) {
        planet.advance(1).value();
        flightMap::awaitStep(planet, 1);
    }
    hold = delayed;
    planet.resizeViewport(width, height, 1);
    SDL_Rect viewport{};
    flightMap::until("smaller unsubmitted viewport did not reach the flight builder", [&] {
        const auto frame = planet.prepare().value();
        viewport = frame->viewport;
        require(planet.presented()->localTerrain == initial, "resizing changed the visible flight");
        if (frame->localTerrain->phase == LocalTerrainPhase::ready) {
            require(!delayed, "the resized flight reused its original appearance");
            return frame->localTerrain->flight->viewport.widthPixels == width;
        }
        return delayed && resized.started();
    });
    require(!delayed || !pendingAppearance.expired(), "missing held appearance of the narrow viewport");
    if (intermediate) {
        const auto boundary = engine::planetRun::describeRevision(*planet.read().snapshot);
        planet.advance(1, boundary.runIdentity, boundary.revision).value();
        flightMap::awaitStep(planet, lastStep);
        if (preparedIntermediate) {
            flightMap::until("latest revision did not reach coverage before Tab", [&] {
                const auto frame = planet.prepare().value();
                require(frame->status.snapshot->sample->time.step == 1 &&
                            frame->localTerrain->flight->viewport.widthPixels == width &&
                            planet.presented()->localTerrain == initial,
                        "missing prepared but unsubmitted resize");
                return physical.started();
            });
        }
    }
    planet.toggleMap().value();
    const auto map = flightMap::submit(planet);
    require(map->mapObserver && map->mapObserver->originMeters == initial->flight->eyeMeters &&
                map->mapObserver->direction == initial->flight->forward && !map->localTerrain,
            "map lost the observer from the submitted flight");
    if (completion == Completion::duringMap) {
        resized.release();
        // The future owns this appearance until the map actually consumes the completed job.
        flightMap::until("the open map did not discard the completed narrow image", [&] {
            planet.pumpLocalTerrain();
            require(planet.mapActive() && planet.presented() == map.get(), "the map closed before consumption");
            return pendingAppearance.expired();
        });
    }
    if (!intermediate) {
        planet.advance(1).value();
        flightMap::awaitStep(planet, lastStep);
    }
    planet.resizeViewport(1088, 900, 1);
    planet.toggleMap().value();
    const auto verify = [&](const PlanetControl::Frame& frame) {
        const auto& local = *frame->localTerrain;
        require(local.phase == LocalTerrainPhase::stale && local.snapshot == initial->snapshot && local.flight &&
                    local.flight == initial->flight && local.flightTerrain == initial->flightTerrain &&
                    local.appearance == initial->appearance && local.terrain == initial->terrain && local.selection &&
                    local.selection->voxel == initial->selection->voxel && local.reading &&
                    local.reading->positionMeters == initial->reading->positionMeters,
                std::format("completion {} after {}x{} (viewport {}x{}), step {}, vertical tangent {} instead of {}, "
                            "native {}, same geometry {}",
                            static_cast<int>(completion), width, height, viewport.w, viewport.h,
                            local.snapshot->sample->time.step, local.flight ? local.flight->tangentHalfVertical : 0,
                            initial->flight->tangentHalfVertical, bool(local.appearance),
                            local.flightTerrain == initial->flightTerrain));
    };
    verify(flightMap::submit(planet));
    if (completion == Completion::intermediateMotion) {
        planet.moveFlight({.outward = 1, .elapsedSeconds = 0.03125}).value();
        verify(flightMap::submit(planet));
    }
    resized.release();
    flightMap::until("next revision was not admitted after resize", [&] {
        verify(flightMap::submit(planet));
        return physical.started() && pendingAppearance.expired();
    });
    physical.release();
    flightMap::until("no complete flight on the requested revision after resize", [&] {
        const auto frame = flightMap::submit(planet);
        if (frame->status.snapshot == initial->snapshot) {
            verify(frame);
            return false;
        }
        require(frame->status.snapshot == planet.read().snapshot, "unsubmitted intermediate resize reached the screen");
        return frame->localTerrain->phase == LocalTerrainPhase::ready;
    });
}
} // namespace

void checkFlightMapResize() {
    checkNewVisit();
    checkRestoredCrop(true);
    checkRestoredCrop(false);
    checkFlightTurnedCrop();
    resizeBeforeMap(Completion::intermediateRevision, 1088, 450);
    // The narrow-layout bars consume 184 pixels. This drawable is exactly half the original viewport.
    resizeBeforeMap(Completion::intermediateMotion, 544, 546);
    resizeBeforeMap(Completion::intermediateRevision, 544, 450);
    resizeBeforeMap(Completion::preparedIntermediate, 544, 450);
    resizeBeforeMap(Completion::preparedIntermediate);
    resizeBeforeMap(Completion::intermediateMotion);
    resizeBeforeMap(Completion::intermediateRevision);
    resizeBeforeMap(Completion::duringMap);
    resizeBeforeMap(Completion::prepared);
    resizeBeforeMap(Completion::afterReturn);
}
} // namespace derivean::application::test
