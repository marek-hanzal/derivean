#include "CheckPresentedFlightPick.hpp"
#include "FlightMapControls.hpp"
#include "FlightSelectionControls.hpp"
#include "camera/fn/FlightMotion.hpp"
#include "camera/fn/FlightProjection.hpp"
#include "mcp/fn/DescribeLocalTerrain.hpp"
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

enum class NextImage { moved, inspected, invalidated, replaced, resized };

void checkDesktopPick(NextImage nextImage) {
    PlanetControl planet;
    planet.showInspector(nextImage == NextImage::inspected);
    const auto visible = flightMap::departure(planet);
    const auto number = planet.presentedFrameNumber();
    const auto& original = *visible->flight;
    const engine::camera::FlightMotion motion{.outward = 1, .elapsedSeconds = 0.0625};
    const auto center = visible->snapshot->reference.centerOfMassMeters;
    const auto moved = engine::camera::moveFlight(engine::camera::flightState(original), center, motion).value();
    if (nextImage == NextImage::moved) {
        // Headless clients can pick after taking a screenshot and never request another image.
        planet.pickLocalTerrain(0.5, 0.5).value();
    }
    planet.moveFlight(motion).value();

    PlanetControl::Frame prepared;
    flightMap::until("second flight view never finished preparation", [&] {
        prepared = planet.prepare().value();
        const auto& local = *prepared->localTerrain;
        require(local.phase != LocalTerrainPhase::ready ||
                    (local.flight && local.flight->eyeMeters != original.eyeMeters),
                "a headless pick after a screenshot retained the old flight image");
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
    const auto column = area.widthPixels * 3 / 5;
    const auto row = area.heightPixels / 2;
    const double horizontal = (column + 0.5) / area.widthPixels;
    const double vertical = (row + 0.5) / area.heightPixels;
    const auto expected = readScreen(*visible, horizontal, vertical);
    require(expected.at("selection").at("status") == "hit" &&
                expected.at("selection").at("voxelCoordinates") != describeVoxelIndex(visible->selection->voxel),
            "the second pixel must identify a different visible voxel");
    if (nextImage == NextImage::inspected) {
        planet.pickPixel(area.leftPixels + column, area.topPixels + row).value();
    } else {
        planet.pick(horizontal, vertical).value();
    }
    const auto selected = planet.localTerrain();
    const auto response = describeLocalTerrain(*selected);
    require(selected->flight == original && selected->terrain == visible->terrain && selected->selection &&
                selected->reading &&
                response.at("selection").at("voxelCoordinates") == expected.at("selection").at("voxelCoordinates") &&
                response.at("reading") == expected.at("reading"),
            "the accepted click did not return the submitted voxel and physical reading to the client");
    require(planet.presentedFrameNumber() == number && planet.presented()->localTerrain == visible &&
                visible->selection->voxel != selected->selection->voxel,
            "a pick changed the submitted screenshot identity");

    auto destination = prepared;
    if (nextImage == NextImage::inspected || nextImage == NextImage::invalidated || nextImage == NextImage::replaced) {
        const auto redraw = planet.prepare().value();
        require(redraw->localTerrain == selected && redraw->selection &&
                    redraw->selection->positionMeters == selected->reading->positionMeters &&
                    planet.prepare().value() == redraw,
                "the submitted eye lost its new inspector reading on retry");
        if (nextImage == NextImage::inspected) {
            require(redraw->inspectorVisible && planet.publish(redraw) && planet.presented() == redraw.get(),
                    "the inspected flight was not published");
        } else {
            if (nextImage == NextImage::replaced) {
                planet.pick(0.5, 0.5).value();
            }
            planet.invalidatePresentation();
            require(!planet.presented() && planet.localTerrain() != selected && !planet.publish(redraw),
                    "a discarded resize image retained its pending pick");
        }
        destination = planet.prepare().value();
    } else if (nextImage == NextImage::resized) {
        planet.resizeViewport(900, 900, 1);
        destination = planet.prepare().value();
        require(destination->localTerrain != selected && destination->localTerrain->flight->viewport.widthPixels == 900,
                "a pending pick reused the old viewport after a resize");
    }
    require(planet.publish(destination) && planet.presented() == destination.get() && !destination->selection &&
                !destination->localTerrain->selection && !destination->localTerrain->reading &&
                engine::camera::flightState(*destination->localTerrain->flight) == moved &&
                planet.localTerrain() == destination->localTerrain,
            "the submitted marker crossed into a different flight window or rewound the move");
    require(!planet.pick(0.5, 0.5), "the previous flight remained selectable after publication");
    std::printf(
        "[flight-selection] seed 42 step 0 | 1088x900 | case %d | %s -> %s | %s m | %.3f m move without marker\n",
        static_cast<int>(nextImage), describeVoxelIndex(visible->selection->voxel).dump().c_str(),
        response.at("selection").at("voxelCoordinates").dump().c_str(),
        response.at("reading").at("positionMeters").dump().c_str(), distance);
}
} // namespace

void checkPresentedFlightPick() {
    for (auto next :
         {NextImage::moved, NextImage::inspected, NextImage::invalidated, NextImage::replaced, NextImage::resized}) {
        checkDesktopPick(next);
    }
    checkPickAuthority();
}
} // namespace derivean::application::test
