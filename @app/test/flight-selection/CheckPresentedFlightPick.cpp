#include "CheckPresentedFlightPick.hpp"
#include "FlightMapControls.hpp"
#include "FlightSelectionControls.hpp"
#include "camera/fn/FlightMotion.hpp"
#include "camera/fn/FlightProjection.hpp"
#include "planet/fn/LocalTerrainRay.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <cstdio>
#include <format>

namespace derivean::application::test {
namespace {
using engine::test::require;

void checkPickAuthority() {
    engine::test::terrainChecks::ControlPoints points;
    engine::test::terrainChecks::addBox(points, {-1, 1, 6370999}, {1, 2, 6371002});
    engine::test::terrainChecks::addBox(points, {-1, 7, 6370999}, {1, 8, 6371002});
    const auto snapshot = snapshotFor(std::move(points), 1);
    LocalTerrainControl terrain;
    constexpr SDL_Rect screen{0, 0, 1089, 725};
    const engine::voxelView::View camera{{0, 1, 6371001}, {0, 0, 1}, {}};
    terrain.enter(camera, screen, true).value();
    const auto first = submit(terrain, snapshot, screen, 0.);
    const auto ray = engine::camera::cameraRay(*first->flight, 0.5, 0.5).value();
    const auto second = submit(terrain, snapshot, screen, 6.);
    require(!terrain.pick(first, ray) && !terrain.pick(first, ray, second.get()),
            "an unsubmitted window authorized an old pick");
    terrain.pick(second, engine::camera::cameraRay(*second->flight, 0.5, 0.5).value()).value();
    const auto marked = submit(terrain, snapshot, screen, 6.);
    require(marked->selection && marked->selection->voxel.coordinateY == 56 && marked->reading,
            "missing second window marker");
    terrain.pick(first, ray, first.get()).value();
    require(submit(terrain, snapshot, screen, 6.) == marked, "submitted pick replaced another window's marker");

    auto empty = ray;
    empty.maximumDistanceMeters = 0.25;
    require(readLocalTerrainRay(*first, empty).selection.status == engine::voxelCollision::CollisionStatus::clear &&
                !terrain.pick(first, empty, first.get()) && submit(terrain, snapshot, screen, 6.) == marked,
            "a miss in the submitted window cleared the next marker");

    auto replacement = std::make_shared<engine::planetRun::Snapshot>(*snapshot, snapshot->sample);
    ++replacement->runIdentity;
    const auto restarted = submit(terrain, replacement, screen, 0.);
    require(!terrain.pick(first, ray, first.get()), "a pick crossed into another run");
    terrain.enter(camera, screen, true).value();
    terrain.update(replacement, screen, engine::camera::flightState(*restarted->flight));
    require(!terrain.pick(restarted, ray, restarted.get()), "a pick crossed into another terrain visit");
}
} // namespace

void checkPresentedFlightPick() {
    PlanetControl planet;
    const auto visible = flightMap::departure(planet);
    const auto number = planet.presentedFrameNumber();
    const auto& original = *visible->flight;
    const engine::camera::FlightMotion motion{.outward = 1, .elapsedSeconds = 0.0625};
    const auto center = visible->snapshot->reference.centerOfMassMeters;
    const auto moved = engine::camera::moveFlight(engine::camera::flightState(original), center, motion).value();
    planet.moveFlight(motion).value();

    PlanetControl::Frame prepared;
    flightMap::until("second flight view never finished preparation", [&] {
        prepared = planet.prepare().value();
        const auto& local = *prepared->localTerrain;
        return local.phase == LocalTerrainPhase::ready && local.flight && local.flight->eyeMeters == moved.eyeMeters;
    });
    const auto& next = *prepared->localTerrain;
    require(planet.presented()->localTerrain == visible && visible->terrain && next.terrain != visible->terrain &&
                visible->snapshot == next.snapshot && !next.selection && !next.reading,
            "expected the submitted marker and a distinct unpublished terrain window");
    const auto distance = world::computeVectorLength(world::subtractVectors(moved.eyeMeters, original.eyeMeters));
    // The difference between two planet-scale positions loses up to a few nanometres.
    engine::test::compare(distance, 64., "unpublished outward displacement (m)", 1e-8);
    require(!planet.pickLocalTerrain(0.5, 0.5), "the headless path picked the previous desktop image");
    const auto picked = planet.pick(0.5, 0.5);
    require(picked.has_value(),
            std::format("submitted flight pick during {:.3f} m move | {}", distance, picked ? "" : picked.error()));
    const auto& area = original.viewport;
    require(planet.pickPixel(area.leftPixels + area.widthPixels * 0.5, area.topPixels + area.heightPixels * 0.5)
                .has_value(),
            "a desktop pixel on the submitted flight was not selectable");
    require(planet.presentedFrameNumber() == number && planet.presented()->localTerrain == visible &&
                visible->selection && visible->reading && planet.prepare().value() == prepared,
            "the pick replaced a submitted image or rewound a prepared move");
    require(planet.publish(prepared) && planet.presented() == prepared.get() && !prepared->selection &&
                !next.selection && !next.reading && engine::camera::flightState(*next.flight) == moved,
            "the submitted marker crossed into a different flight window");
    require(!planet.pick(0.5, 0.5), "the previous flight remained selectable after publication");
    checkPickAuthority();
    std::printf("[flight-selection] seed 42 step 0 | 1088x900 | visible marker picked by screen and pixel | "
                "%.3f m prepared move published without old marker | headless, run and visit isolated\n",
                distance);
}
} // namespace derivean::application::test
