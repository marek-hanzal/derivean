#include "FlightSelectionControls.hpp"
#include "camera/fn/FlightProjection.hpp"
#include "planet/fn/LocalTerrainRay.hpp"
#include "terrain-stream/schema/TerrainFrame.hpp"
#include "voxel-grid/fn/VoxelGrid.hpp"
#include "voxel-render/fn/VoxelFaceStorage.hpp"
#include <cmath>
#include <format>

namespace derivean::application::test {
namespace {
namespace material = engine::test::voxelControl;
using engine::test::compare;
using engine::test::require;
using engine::test::terrainChecks::addBox;
using engine::test::terrainChecks::checked;
using engine::test::terrainChecks::ControlPoints;

LocalTerrainControl::Snapshot boxes(bool foreground) {
    ControlPoints points;
    if (foreground) {
        addBox(points, {0.046875, 1.5, 0}, {0.75, 1.75, 0.5});
        material::assignIron(points, 1800);
    }
    ControlPoints rear;
    addBox(rear, {0.046875, 4.125, 0}, {0.75, 4.5, 0.5});
    material::assignIron(rear, 2700);
    points.append_range(rear);
    const world::SpatialLayout layout{{{-8e6, -8e6, -8e6}, {8e6, 8e6, 8e6}}, 1024, 500000};
    const auto matter = checked(world::makeMatterView(points, 1, layout));
    const engine::voxelStream::Source source{
        {516, 1, simulation::time::deepTimeBoundary(1, 128).value()}, matter, material::ironColumn(matter)};
    return snapshotFor(source, FlightMeasurements::withGravity);
}

LocalTerrainControl::Snapshot inclined() {
    constexpr world::Vector3Double first{-0.1787109375, 1, -2}, second{1.5166015625, 8, 0}, third{-0.1787109375, 1, 2},
        fourth{3.8212890625, 1, 0};
    return snapshotFor({material::uniformMatter({{first, second, third, fourth}}, 0)}, 1);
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
    checkPage(false, false);
    checkPage(false, true);
    checkPage(true, true);
}
} // namespace derivean::application::test
