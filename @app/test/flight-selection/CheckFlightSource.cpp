#include "FlightSelectionControls.hpp"
#include "camera/fn/FlightProjection.hpp"
#include "mcp/fn/DescribeLocalTerrain.hpp"
#include "planet/fn/LocalTerrainRay.hpp"
#include "voxel-grid/fn/VoxelGrid.hpp"
#include "voxel-material/fn/ProjectVoxelMaterial.hpp"
#include "voxel-stream/schema/Frame.hpp"
#include <cstdio>
#include <numbers>

namespace derivean::application::test {
namespace {
using engine::test::compare;
using engine::test::require;
using engine::test::terrainChecks::addBox;
using engine::test::terrainChecks::checked;
using engine::test::terrainChecks::ControlPoints;

enum class Scene { rearWall, frontWall, opening, mixed, transferred };

ControlPoints geometryFor(Scene scene) {
    ControlPoints points;
    const auto slab = [&](double minimumX, double maximumX, double minimumY, double maximumY) {
        addBox(points, {minimumX, minimumY, 6370999}, {maximumX, maximumY, 6371002});
    };
    if (scene == Scene::frontWall) {
        slab(-1, 0.03125, 2.03125, 3);
        slab(0.03515625, 0.0546875, 2.0546875, 3);
    } else if (scene == Scene::rearWall || scene == Scene::opening) {
        if (scene == Scene::opening) {
            slab(0.0078125, 0.01171875, 2.03125, 2.046875);
            slab(0.046875, 1, 2.03125, 2.046875);
            addBox(points, {0.01171875, 2.03125, 6370999}, {0.046875, 2.046875, 6371001});
            addBox(points, {0.01171875, 2.03125, 6371001.125}, {0.046875, 2.046875, 6371002});
        } else {
            slab(0.0078125, 1, 2.03125, 2.046875);
        }
        slab(-1, 0.0546875, 2.0546875, 3);
    } else {
        if (scene == Scene::mixed) {
            // Disconnected pieces contribute to a single occupied cell. The optical source owns only part.
            slab(-1, 0.1015625, 0, 1.828125);
            slab(0.109375, 1, 0, 1.828125);
        } else {
            // The neighboring 1/4 cell supplies the visible material but no volume to the full cell.
            slab(-1, 1, 0, 1.875);
            slab(-1, 1, 1.875, 1.90625);
        }
        slab(-1, 1, 2.03125, 3);
    }
    return points;
}

void checkSource(Scene scene) {
    const bool oblique = scene != Scene::mixed && scene != Scene::transferred;
    const bool visible = scene == Scene::frontWall || scene == Scene::opening;
    constexpr double axis = 1 / std::numbers::sqrt2;
    const engine::camera::FlightState pose =
        oblique ? engine::camera::FlightState{{-2.015625, 0, 6371001.0625}, {axis, -axis, 0}, {0, 0, 1}, 0, 1024}
                : engine::camera::FlightState{{0.0625, 1, 6371001.0625}, {1, 0, 0}, {0, 0, 1}, 0, 1024};
    // The thin oblique controls exceed the gravity integration budget. Exercise the S01,
    // collision and screen readbacks there without claiming an inspector measurement.
    const auto snapshot = snapshotFor(geometryFor(scene), 1,
                                      oblique ? FlightMeasurements::geometryOnly : FlightMeasurements::withGravity);
    LocalTerrainControl terrain;
    constexpr SDL_Rect screen{0, 0, 1089, 725};
    terrain.enter({{0, 1, 6371001}, {0, 0, 1}, {}}, screen, true).value();
    const auto frame = submit(terrain, snapshot, screen, pose);
    const auto ray = checked(engine::camera::pixelRay(*frame->flight, 544, 362));
    const auto result = readLocalTerrainRay(*frame, ray);
    require(result.matter && result.matter->crossings.size() >= 2 && result.collision.contact,
            "missing source control");
    const auto& crossings = result.matter->crossings;
    const auto& first = crossings.front();
    const auto& contact = *result.collision.contact;
    const auto index = engine::voxelGrid::VoxelIndex{oblique ? -1 : 0, oblique ? 16 : 14, 50968008};
    require(contact.voxel == index && first.entering == oblique, "wrong cell or polarity");
    if (oblique) {
        require(contact.face == engine::voxelGrid::VoxelFace::negativeY, "unexpected oblique normal");
        compare(contact.distanceMeters, 2 * std::numbers::sqrt2 - 0.015625, "oblique Jolt contact (m)", 1e-6);
        const double entry = scene == Scene::opening ? 2.0546875 : 2.03125;
        compare(first.distanceMeters, entry * std::numbers::sqrt2 - 0.015625, "first entry (m)", 1e-10);
        if (scene != Scene::opening) {
            compare(crossings[1].distanceMeters, 2.046875 * std::numbers::sqrt2 - 0.015625, "first exit (m)", 1e-10);
            compare(crossings.at(2).distanceMeters, 2.0546875 * std::numbers::sqrt2 - 0.015625, "next entry (m)",
                    1e-10);
        }
    }
    const auto source = std::ranges::find_if(frame->terrain->regions, [&](const auto& region) {
        return region.product && region.product->geometry && containsVoxel(region.product->geometry->box, index);
    });
    require(source != frame->terrain->regions.end(), "missing submitted geometry");
    const auto& geometry = *source->product->geometry;
    const auto* voxel = findVoxel(geometry, index);
    require(voxel, "native ray did not identify an occupied voxel");
    const auto material = checked(render::projectVoxelMaterial(geometry, *voxel, snapshot->material)).value();
    const auto volumes = volumeContributions(geometry, *voxel);
    double total = 0, matched = 0;
    for (const auto& volume : volumes) {
        total += volume.occupiedCubicMeters;
        if (volume.point == first.point) {
            matched += volume.occupiedCubicMeters;
        }
    }
    const double fraction = scene == Scene::frontWall     ? 0.75
                            : scene == Scene::mixed       ? 0.5859375
                            : scene == Scene::transferred ? 1.
                                                          : 0.5625;
    compare(total * 512, fraction, "volume fraction of 1/8 m cell", 1e-12);
    require((material.sourcePoint == first.point) == (scene != Scene::rearWall) &&
                (visible                 ? matched == total
                 : scene == Scene::mixed ? matched > 0 && matched < total
                                         : matched == 0),
            "the control did not distinguish physical volume ownership from projected material");
    const auto data = readScreen(*frame, 0.5, 0.5);
    const bool picked = result.selection.contact.has_value();
    std::printf("scene %d S01 %u texture %u first volume %.9g of %.9g cell, expected %d picked %d\n",
                static_cast<int>(scene), first.point, material.sourcePoint, matched * 512, total * 512, visible,
                picked);
    std::fflush(stdout);
    require(data.at("matter").at("status") == "hit" && data.at("collision").at("status") == "hit" &&
                picked == visible && (data.at("selection").at("status") == "hit") == visible &&
                data.contains("voxel") == visible,
            "native pick crossed a different physical boundary");
    compare(data.at("matter").at("distanceMeters"), first.distanceMeters, "retained S01 crossing (m)", 1e-10);
    if (!visible) {
        const auto rejected = terrain.pick(frame, ray);
        require(!rejected && rejected.error() == "No visible voxel at that location.", "expected an occluded pick");
        const auto submitted = submit(terrain, snapshot, screen, pose);
        const auto inspector = describeLocalTerrain(*submitted);
        require(!inspector.contains("selection") && !inspector.contains("reading"), "inspector retained hidden wall");
    }
}
} // namespace

void checkFlightSource() {
    for (const auto scene : {Scene::rearWall, Scene::frontWall, Scene::opening, Scene::mixed, Scene::transferred}) {
        checkSource(scene);
    }
}
} // namespace derivean::application::test
