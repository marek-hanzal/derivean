#include "FlightMapControls.hpp"
#include "FlightSelectionControls.hpp"
#include "camera/fn/FlightProjection.hpp"
#include "planet/fn/LocalTerrainInterface.hpp"
#include "planet/fn/LocalTerrainRay.hpp"
#include "planet/fn/LocalTerrainVisibility.hpp"
#include "terrain-stream/schema/TerrainFrame.hpp"
#include "voxel-grid/fn/VoxelGrid.hpp"
#include "voxel-render/fn/VoxelFaceStorage.hpp"
#include "voxel-view/fn/FlightSafety.hpp"
#include <cmath>
#include <format>
#include <future>
#include <numbers>

namespace derivean::application::test {
namespace {
namespace material = engine::test::voxelControl;
using engine::test::compare;
using engine::test::require;
using engine::test::terrainChecks::addBox;
using engine::test::terrainChecks::checked;
using engine::test::terrainChecks::ControlPoints;

LocalTerrainControl::Snapshot boxes(bool foreground, std::uint64_t revision = 1, double frontMeters = 1.5) {
    ControlPoints points;
    if (foreground) {
        addBox(points, {0.046875, frontMeters, 0}, {0.75, frontMeters + 0.25, 0.5});
        material::assignIron(points, 1800);
    }
    ControlPoints rear;
    addBox(rear, {0.046875, 4.125, 0}, {0.75, 4.5, 0.5});
    material::assignIron(rear, 2700);
    points.append_range(rear);
    const world::SpatialLayout layout{{{-8e6, -8e6, -8e6}, {8e6, 8e6, 8e6}}, 1024, 500000};
    const auto matter = checked(world::makeMatterView(points, revision, layout));
    const engine::voxelStream::Source source{{516, revision, simulation::time::deepTimeBoundary(revision, 128).value()},
                                             matter,
                                             material::ironColumn(matter)};
    return snapshotFor(source, FlightMeasurements::withGravity);
}

LocalTerrainControl::Snapshot inclined() {
    constexpr world::Vector3Double first{-0.1787109375, 1, -2}, second{1.5166015625, 8, 0}, third{-0.1787109375, 1, 2},
        fourth{3.8212890625, 1, 0};
    return snapshotFor({material::uniformMatter({{first, second, third, fourth}}, 0)}, 1);
}

void checkUncoveredPage() {
    using engine::voxelCollision::CollisionStatus;
    constexpr SDL_Rect screen{0, 0, 513, 321};
    LocalTerrainControl terrain;
    terrain.enter({{0, 1, 0}, {0, 0, 1}, {}}, screen, true).value();
    engine::camera::FlightState pose{{0.009765625, 1.25, 0.0625}, {1, 0, 0}, {0, 0, 1}, 0, 1};
    const auto original = boxes(true);
    const auto before = submit(terrain, original, screen, pose);
    const auto ray = checked(engine::camera::pixelRay(*before->flight, 256, 160));
    const auto hit = readLocalTerrainRay(*before, ray);
    require(hit.matter && hit.matter->crossings.empty() && hit.collision.contact &&
                hit.collision.contact->voxel.coordinateY == 33 &&
                coveredByFlightPage(*before, ray, 0.25 - before->flight->nearMeters, {}),
            "The original frame needs the front page and only the rear box covered by Jolt");

    // One update can only start a new appearance. The previous page would be 23.4375 mm
    // from the new eye, though physical matter remains 37.109375 mm to the side.
    pose.eyeMeters.coordinateY = 1.4765625;
    const auto retreat = boxes(true, 2, 1.75);
    require(terrain.update(retreat, screen, pose, true) == CollisionStatus::clear &&
                terrain.frame()->phase == LocalTerrainPhase::pending && !terrain.frame()->flightTerrain,
            "An old display page reached the new eye outside Jolt coverage");
    const auto safe = submit(terrain, retreat, screen, pose);
    require(terrain.update(retreat, screen, pose, true) == CollisionStatus::clear && terrain.frame() == safe,
            "The original eye must be clear after retreat");

    const auto advance = boxes(true, 3);
    // A queued ascent was clear, but Tab restores the earlier submitted eye before the next image.
    auto farther = pose;
    farther.eyeMeters.coordinateY = 1.25;
    submit(terrain, advance, screen, farther);
    require(terrain.update(advance, screen, pose, true) == CollisionStatus::unavailable &&
                terrain.frame()->phase == LocalTerrainPhase::pending && !terrain.frame()->flightTerrain,
            "The same revision showed a page before checking the restored eye");
    const auto after = submit(terrain, advance, screen, pose);
    const auto contact = readLocalTerrainRay(*after, checked(engine::camera::pixelRay(*after->flight, 256, 160)));
    require(contact.matter && contact.matter->crossings.empty() && contact.collision.contact &&
                contact.collision.contact->voxel.coordinateY == 12 &&
                terrain.update(advance, screen, pose, true) == CollisionStatus::hit,
            "The advancing voxel edge never reached the native eye check");
    pose.eyeMeters.coordinateY = 1.4375;
    const auto outside = submit(terrain, advance, screen, pose);
    const auto away = checked(engine::voxelView::moveFlight(pose, *advance, {.outward = 1, .elapsedSeconds = 0.25},
                                                            outside->flightSource.get()));
    require(away.status == CollisionStatus::clear && away.flight.eyeMeters.coordinateY < pose.eyeMeters.coordinateY,
            "An uncovered display page trapped a clear eye moving away");
}

void checkLowerWindowExit() {
    using engine::voxelCollision::CollisionStatus;
    constexpr SDL_Rect screen{0, 0, 513, 321};
    LocalTerrainControl terrain;
    terrain.enter({{0, 1, 0}, {0, 0, 1}, {}}, screen, true).value();
    const engine::camera::FlightState pose{
        {0.3984375, 2.0390625, 0.25}, {1, 0, 0}, {0, -1, 0}, -std::numbers::pi / 2, 1};
    // The rear box keeps the lower edge at Y = 2 m. The stationary eye fits with only 7 mm to spare.
    submit(terrain, boxes(true, 1, 3.625), screen, pose);
    const auto advance = boxes(true, 2, 2.125);
    const auto frame = submit(terrain, advance, screen, pose);
    require(terrain.update(advance, screen, pose, true) == CollisionStatus::clear,
            "The approaching wall should leave the stationary eye clear");
    const auto away = checked(engine::voxelView::moveFlight(pose, *advance, {.outward = 1, .elapsedSeconds = 0.25},
                                                            frame->flightSource.get()));
    compare(away.flight.eyeMeters.coordinateY, 1.7890625, "Flight through the lower window edge Y (m)", 1e-14);
    require(away.status == CollisionStatus::clear, "A native window edge blocked a safe exit");
}

void checkResizedDeparture() {
    using engine::voxelCollision::CollisionStatus;
    std::future<void> ready;
    std::promise<std::shared_ptr<const render::FlightTerrain>> exterior;
    auto first = exterior.get_future();
    bool held = false;
    LocalTerrainControl terrain([&](const auto& coverage, auto regions, const auto* native, const auto* previous,
                                    auto tiles) {
        if (native && !held) {
            held = true;
            // Recreate the first exterior-only product even if this machine completed Jolt in one poll.
            exterior.set_value(checked(render::prepareFlightTerrain(coverage, regions)));
            require(ready.wait_for(std::chrono::seconds(10)) == std::future_status::ready, "Native release timed out");
        }
        return render::prepareFlightTerrain(coverage, regions, native, previous, tiles);
    });
    std::promise<void> release;
    ready = release.get_future();
    constexpr SDL_Rect screen{0, 0, 513, 321};
    terrain.enter({{0, 1, 0}, {0, 0, 1}, {}}, screen, true).value();
    const auto source = boxes(true, 3);
    const double scale = 1 / std::sqrt(257.);
    const engine::camera::FlightState pose{{0.009765625, 1.4765625, 0.0625}, {16 * scale, -scale, 0}, {0, 0, 1}, 0, 1};
    flightMap::until("Native image never started", [&] {
        require(terrain.update(source, screen, pose, true) == CollisionStatus::unavailable, "Expected unresolved eye");
        return first.wait_for(std::chrono::seconds(0)) == std::future_status::ready;
    });
    LocalTerrainFrame displayed;
    displayed.snapshot = source;
    displayed.flight = terrain.frame()->flight;
    displayed.flightTerrain = first.get();
    const auto center = checked(engine::camera::cameraRay(*displayed.flight, 0.5, 0.5));
    const auto target = checked(engine::voxelView::findFlightTarget(*source, center, pose));
    require(hasFlightImage(displayed) && showsFlightSurface(*displayed.flightTerrain, center, target.crossing) &&
                std::abs(target.crossing.positionMeters.coordinateY - 4.125) < 1e-10,
            "The original crosshair must reach the rear box through the physical opening");
    release.set_value();
    const auto resized = submit(terrain, source, {0, 0, 515, 321}, pose);
    const auto ray = checked(engine::camera::pixelRay(*resized->flight, 240, 160));
    const auto hit = readLocalTerrainRay(*resized, ray);
    require(hit.matter && hit.matter->crossings.empty() && hit.selection.contact &&
                hit.selection.contact->voxel.coordinateY == 12 && hit.selection.contact->distanceMeters < 0.01 &&
                checked(engine::voxelView::moveFlight(pose, *source, {}, resized->flightSource.get())).status ==
                    CollisionStatus::hit,
            "Switching to the newly built terrain should expose a visible face within the eye");
}

void checkPage(bool oblique, bool foreground) {
    const auto snapshot = oblique ? inclined() : boxes(foreground);
    constexpr SDL_Rect screen{0, 0, 513, 321};
    LocalTerrainControl terrain;
    terrain.enter({{0, 1, 0}, {0, 0, 1}, {}}, screen, true).value();
    engine::camera::FlightState pose{{0.015625, 1.25, 0.0625}, {1, 0, 0}, {0, 0, 1}, 0, 1};
    if (oblique) {
        // Keep the settled window while moving across the native region boundary.
        const double scale = 1 / std::sqrt(17.);
        pose.right = {4 * scale, -scale, 0};
        pose.eyeMeters = {0.109375, 2.25, 0.0625};
        submit(terrain, snapshot, screen, pose);
        pose.eyeMeters = {-0.015625, 1.75, 0.0625};
    }
    const auto frame = submit(terrain, snapshot, screen, pose);
    const auto ray = checked(engine::camera::pixelRay(*frame->flight, 256, 160));
    const auto hit = readLocalTerrainRay(*frame, ray);
    const auto voxel = oblique ? engine::voxelGrid::VoxelIndex{1, 18, 0} : engine::voxelGrid::VoxelIndex{0, 33, 0};
    require(hit.matter && hit.matter->crossings.empty() != oblique && hit.collision.contact &&
                hit.collision.contact->voxel == voxel && !frame->flightTerrain->pages.empty(),
            "Missing physical, streamed or contact control for a foreground page");
    if (oblique) {
        compare(hit.matter->crossings.front().positionMeters.coordinateY, 4.125, "physical entry Y (m)", 1e-10);
    }
    // Before page publication the same native contact is visible over the covered S01 exterior.
    const auto& source = *frame->flightSource;
    auto preceding = std::make_shared<LocalTerrainFrame>(*frame);
    preceding->flightTerrain = checked(render::prepareFlightTerrain(*source.coverage, source.visibleRegions,
                                                                    frame->terrain.get(), frame->flightTerrain.get()));
    const auto before = readScreen(*preceding, 0.5, 0.5);
    require(before.at("selection").at("status") == "hit" && terrain.pick(preceding, ray),
            "No visible native contact without the foreground page");
    const auto observed = readScreen(*frame, 0.5, 0.5);
    auto expanded = std::make_shared<render::FlightTerrain>(*frame->flightTerrain);
    bool compact = false;
    for (auto& page : expanded->pages) {
        if (page.appearance->pageFaces.empty()) {
            continue;
        }
        compact = true;
        auto geometry = std::make_shared<render::VoxelTerrain>(*page.appearance);
        for (std::size_t index = 0; index < geometry->pageFaces.size(); ++index) {
            geometry->faces.push_back(render::voxelFaceAt(*geometry, index));
        }
        geometry->pageFaces.clear();
        page.appearance = std::move(geometry);
    }
    LocalTerrainFrame full = *frame;
    full.flightTerrain = expanded;
    require((compact || !foreground) && readScreen(full, 0.5, 0.5) == observed,
            "Reading a compact and an expanded display page gave different results");
    const auto picked = terrain.pick(frame, ray);
    const auto after = submit(terrain, snapshot, screen, pose);
    require(observed.at("collision") == before.at("collision") && observed.at("support") == before.at("support") &&
                observed.at("matter") == before.at("matter"),
            "A page changed the physical reading");
    require(hit.selection.contact.has_value() != foreground && picked.has_value() != foreground &&
                observed.at("selection").at("status") == (foreground ? "unavailable" : "hit") &&
                observed.contains("voxel") != foreground && after->selection.has_value() != foreground &&
                after->reading.has_value() != foreground,
            std::format("Unexpected pick through a page, inclined {}, foreground {}, raw Jolt {} m", oblique,
                        foreground, hit.collision.contact->distanceMeters));
}
} // namespace

void checkFlightPages() {
    checkUncoveredPage();
    checkLowerWindowExit();
    checkResizedDeparture();
    checkPage(false, false);
    checkPage(false, true);
    checkPage(true, true);
}
} // namespace derivean::application::test
