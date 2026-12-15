#include "CheckFlightMapReturn.hpp"
#include "FlightMapControls.hpp"
#include "FlightSelectionControls.hpp"
#include "camera/fn/FlightProjection.hpp"
#include "terrain-detail/fn/SelectDetail.hpp"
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
} // namespace

void checkFlightTurnedCrop() {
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
    const auto first = cropScene(1), next = cropScene(2);
    terrain.enter({{1, 1, 6371001}, {0, 0, 1}, {}}, wide, true).value();
    const engine::camera::FlightState pose{{1, 0, 6371001}, {1, 0, 0}, {0, 0, 1}, 0, 1024};
    auto turned = pose;
    turned.right = {std::cos(0.2), -std::sin(0.2), 0};
    auto away = turned;
    away.eyeMeters.coordinateZ += 64;
    const auto initial = submit(terrain, first, wide, pose);
    terrain.pick(initial, engine::camera::cameraRay(*initial->flight, 0.5, 0.5).value()).value();
    // Have the stream prepare the wider heading before consuming its result on the next revision.
    // The worker releases its reference to the narrow source after installing the new one.
    flightMap::until("missing unsubmitted wide source", [&] {
        const auto narrowImage = submit(terrain, first, narrow, turned);
        const auto& source = narrowImage->flightSource;
        const auto references = source.use_count();
        terrain.update(first, wide, pose, narrowImage);
        if (terrain.frame()->flightSource != source) {
            return false;
        }
        flightMap::until("the stream retained the previous narrow source", [&] {
            return source.use_count() <= references;
        });
        return true;
    });
    terrain.update(next, wide, away);
    flightMap::until("missing delayed physical coverage", [&] {
        return held.started();
    });
    terrain.update(next, narrow, turned);
    const auto displayed = terrain.frame();
    require(displayed && displayed->flight && displayed->flightSource &&
                displayed->flightSource->view == *initial->flight &&
                displayed->flightTerrain == initial->flightTerrain && displayed->flight->viewport.widthPixels == 800 &&
                displayed->flight->right == turned.right && displayed->selection && displayed->reading,
            "missing submitted narrow turn on reused wide geometry");
    const auto& source = *displayed->flightSource;
    require(source.coverage->regions.size() == 2 && source.visibleRegions.size() == 1,
            "unexpected coverage at the narrow turn");
    terrain.update(next, narrow, away, displayed);
    terrain.update(next, narrow, turned, displayed);
    for (const int width : {800, 1200, 1600}) {
        terrain.update(next, {0, 0, width, 600}, turned, displayed);
        const auto frame = terrain.frame();
        require(frame && frame->flight, "the resized turn lost its projection");
        const auto& view = *frame->flight;
        const auto visible = checked(engine::terrainDetail::selectDetail(*source.coverage, view));
        require(frame->phase == LocalTerrainPhase::stale && frame->snapshot == first &&
                    frame->terrain == displayed->terrain && view.right == turned.right &&
                    view.eyeMeters == turned.eyeMeters && frame->selection &&
                    frame->selection->voxel == displayed->selection->voxel && frame->reading &&
                    frame->reading->positionMeters == displayed->reading->positionMeters &&
                    visible.visibleRegions == source.visibleRegions,
                std::format("restored turn at width {} needs {} regions, retained {} with tangent {}", width,
                            visible.visibleRegions.size(), source.visibleRegions.size(), view.tangentHalfVertical));
        engine::test::compare(view.tangentHalfVertical / initial->flight->tangentHalfVertical, 800. / width,
                              "restored turned vertical tangent over original", 1e-14);
    }
    held.release();
    const auto ready = submit(terrain, next, wide, turned);
    require(ready->snapshot == next && ready->flightSource->visibleRegions.size() == 2 &&
                ready->flight->tangentHalfVertical == initial->flight->tangentHalfVertical,
            "the wide turn never acquired its second region");
}
} // namespace derivean::application::test
