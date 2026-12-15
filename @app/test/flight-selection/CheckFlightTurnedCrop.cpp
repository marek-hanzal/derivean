#include "CheckFlightMapReturn.hpp"
#include "FlightMapControls.hpp"
#include "FlightSelectionControls.hpp"
#include "camera/fn/FlightProjection.hpp"
#include "terrain-detail/fn/SelectDetail.hpp"
#include <algorithm>
#include <cmath>
#include <format>

namespace derivean::application::test {
namespace {
using engine::test::require;
using engine::test::terrainChecks::checked;

LocalTerrainControl::Snapshot cropScene(std::uint64_t revision) {
    engine::test::terrainChecks::ControlPoints points;
    engine::test::terrainChecks::addBox(points, {0.25, 1, 6371000.5}, {1.75, 2, 6371001.5});
    // The second region enters only the widened frustum of the turned eye.
    engine::test::terrainChecks::addBox(points, {21, 10, 6371000.5}, {22, 11, 6371001.5});
    return snapshotFor(std::move(points), revision);
}

void checkCrop(int initialWidth, double turn) {
    flightMap::Gate held, unused;
    LocalTerrainControl terrain(render::prepareFlightTerrain,
                                [&](const auto& source, const auto* previous, std::stop_token stop) {
                                    if (source.revision.revision == 2) {
                                        held.hold(stop);
                                    }
                                    return engine::terrainDetail::buildCoverage(source, previous, stop);
                                });
    const flightMap::ReleaseOnExit guard{held, unused};
    constexpr SDL_Rect wide{0, 0, 1600, 600}, narrow{0, 0, 800, 600};
    const SDL_Rect original{0, 0, initialWidth, 600};
    const auto first = cropScene(1), next = cropScene(2);
    terrain.enter({{1, 1, 6371001}, {0, 0, 1}, {}}, original, true).value();
    engine::camera::FlightState pose{{1, 0, 6371001}, {1, 0, 0}, {0, 0, 1}, 0, 1024};
    const auto initial = submit(terrain, first, original, pose);
    terrain.pick(initial, engine::camera::cameraRay(*initial->flight, 0.5, 0.5).value()).value();
    auto displayed = submit(terrain, first, original, pose);
    if (turn != 0) {
        const auto straight = pose;
        pose.right = {std::cos(turn), -std::sin(turn), 0};
        // Let the stream replace its narrow source without submitting the straight, wide camera.
        flightMap::until("missing unsubmitted wide source", [&] {
            displayed = submit(terrain, first, narrow, pose);
            const auto& source = displayed->flightSource;
            const auto references = source.use_count();
            terrain.update(first, wide, straight, displayed);
            if (terrain.frame()->flightSource != source) {
                return false;
            }
            flightMap::until("the stream retained the previous narrow source", [&] {
                return source.use_count() <= references;
            });
            return true;
        });
    }
    const auto marker = displayed;
    auto away = pose;
    away.eyeMeters.coordinateZ += 64;
    const int coveredWidth = turn == 0 ? initialWidth : narrow.w;
    const auto resized = coveredWidth == narrow.w ? wide : narrow;
    terrain.update(next, resized, turn == 0 ? pose : away, displayed);
    flightMap::until("missing delayed physical coverage", [&] {
        return held.started();
    });
    displayed = terrain.frame();
    for (const int width : {resized.w, 800, 1000, 1200, 1600, 800, 1600, 800}) {
        // Each return receives the actual preceding crop, including that of the previous return.
        terrain.update(next, resized, away, displayed);
        terrain.update(next, {0, 0, width, 600}, pose, displayed);
        displayed = terrain.frame();
        require(displayed && displayed->flight && displayed->flightSource, "the resized flight lost its projection");
        const auto& view = *displayed->flight;
        const auto& source = *displayed->flightSource;
        const auto visible = checked(engine::terrainDetail::selectDetail(*source.coverage, view));
        require(displayed->phase == LocalTerrainPhase::stale && displayed->snapshot == first &&
                    displayed->terrain == marker->terrain && view.right == pose.right &&
                    view.eyeMeters == pose.eyeMeters && view.viewport.widthPixels == static_cast<unsigned>(width) &&
                    displayed->selection && displayed->reading &&
                    displayed->selection->voxel == marker->selection->voxel &&
                    displayed->reading->positionMeters == marker->reading->positionMeters &&
                    visible.visibleRegions == source.visibleRegions && visible.visibleRegions.size() == 1,
                std::format("return at width {} and yaw {} needs {} regions, retained {} with tangent {}", width, turn,
                            visible.visibleRegions.size(), source.visibleRegions.size(), view.tangentHalfVertical));
        engine::test::compare(view.tangentHalfVertical / initial->flight->tangentHalfVertical,
                              std::min(1., static_cast<double>(coveredWidth) / width), "restored tangent over original",
                              1e-14);
    }
    held.release();
    const auto ready = submit(terrain, next, wide, pose);
    require(ready->snapshot == next && ready->flightSource->visibleRegions.size() == (turn == 0 ? 1U : 2U) &&
                ready->flight->tangentHalfVertical == initial->flight->tangentHalfVertical,
            "the wide flight never acquired its physical coverage");
}
} // namespace

void checkFlightTurnedCrop() {
    checkCrop(800, 0);
    checkCrop(1600, 0);
    checkCrop(1600, 0.2);
}
} // namespace derivean::application::test
