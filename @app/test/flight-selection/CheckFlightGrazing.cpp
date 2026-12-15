#include "FlightSelectionControls.hpp"
#include "camera/fn/FlightProjection.hpp"
#include "planet/fn/LocalTerrainInterface.hpp"
#include "planet/fn/LocalTerrainRay.hpp"
#include "voxel-grid/fn/VoxelGrid.hpp"
#include "voxel-stream/schema/Frame.hpp"
#include <cmath>
#include <cstdio>
#include <format>
#include <numbers>

namespace derivean::application::test {
namespace {
using engine::test::compare;
using engine::test::require;
using engine::test::terrainChecks::addBox;
using engine::test::terrainChecks::checked;
using engine::test::terrainChecks::ControlPoints;

enum class Path { lateral, fromInside, fromOutside, singleSlab };

ControlPoints makeLayers(Path path, bool foreground) {
    ControlPoints points;
    if (path == Path::singleSlab) {
        addBox(points, {-1, 1.953125, 6370999}, {1, 2.125, 6371002});
        return points;
    }
    if (path == Path::lateral) {
        if (foreground) {
            addBox(points, {-0.5, -0.5, -0.04}, {0.5, 0.5, 0.05});
        }
        addBox(points, {0.03, -0.5, 0.15}, {0.5, 0.5, 0.5});
        return points;
    }
    const bool inside = path == Path::fromInside;
    const double sine = inside ? 0.15 : 0.12;
    const double cosine = std::sqrt(1 - sine * sine);
    const double intercept = inside ? 1.5 : 2.92;
    // Signed normal distance on the ray X = 0.005 m is (Z - intercept) * sine.
    const auto inclined = [&](double start, double end, double minimumZ, double maximumZ) {
        ControlPoints slab;
        addBox(slab, {start, -0.5, minimumZ}, {end, 0.5, maximumZ});
        for (auto& volume : slab) {
            for (auto& vertex : volume.extent.cornersMeters) {
                vertex.coordinateX = 0.005 + (vertex.coordinateX - (vertex.coordinateZ - intercept) * sine) / cosine;
            }
        }
        points.append_range(slab);
    };
    if (inside) {
        if (foreground) {
            addBox(points, {-0.5, -0.5, 0.95}, {0.5, 0.5, 1.025});
        }
        inclined(0, 0.5, 1.05, 2);
    } else {
        if (foreground) {
            inclined(0, 0.005, 2.75, 3.5);
        }
        inclined(0.01116, 0.5, 2, 3.5);
    }
    return points;
}

void checkPath(Path path, bool foreground, double nearZ, std::initializer_list<double> distances,
               double nativeDistance) {
    const bool slab = path == Path::singleSlab;
    const engine::camera::FlightState pose =
        slab ? engine::camera::FlightState{{0.0625, 1, 6371001.0625}, {1, 0, 0}, {0, 0, 1}, 0, 1024}
             : engine::camera::FlightState{{path == Path::lateral ? 0.01 : 0.005, 0.06, nearZ - 0.015625},
                                           {1, 0, 0},
                                           {0, 0, 1},
                                           std::numbers::pi / 2,
                                           1024};
    const auto snapshot = snapshotFor(makeLayers(path, foreground), 1,
                                      foreground ? FlightMeasurements::geometryOnly : FlightMeasurements::withGravity);
    LocalTerrainControl terrain;
    constexpr SDL_Rect screen{0, 0, 1089, 725};
    terrain.enter({{0, 1, slab ? 6371001. : 1.}, {0, 0, 1}, {}}, screen, true).value();
    const auto frame = submit(terrain, snapshot, screen, pose);
    const auto ray = checked(engine::camera::pixelRay(*frame->flight, 544, 362));
    const auto result = readLocalTerrainRay(*frame, ray);
    require(result.matter && result.matter->crossings.size() == distances.size() && result.collision.contact,
            "missing grazing control");
    const auto& crossings = result.matter->crossings;
    for (std::size_t index = 0; index < distances.size(); ++index) {
        compare(crossings[index].distanceMeters, distances.begin()[index], "physical grazing crossing (m)", 1e-10);
    }
    const auto& contact = *result.collision.contact;
    compare(contact.distanceMeters, nativeDistance, "native grazing intersection (m)", 1e-6);
    require(contact.face == (slab ? engine::voxelGrid::VoxelFace::negativeY : engine::voxelGrid::VoxelFace::negativeZ),
            "unexpected grazing orientation");
    const auto data = readScreen(*frame, 0.5, 0.5);
    const bool visible = result.selection.contact.has_value();
    require((data.at("selection").at("status") == "hit") == visible && data.contains("voxel") == visible &&
                data.at("collision").at("status") == "hit" &&
                (data.at("matter").at("status") == "hit") == !crossings.empty(),
            "MCP and pick disagree at grazing incidence");
    std::printf("path %d foreground %d native %.9g m, expected %d picked %d\n", static_cast<int>(path), foreground,
                contact.distanceMeters, !foreground, visible);
    std::fflush(stdout);
    require(visible == !foreground, "incorrect first layer at grazing incidence");
    const auto picked = terrain.pick(frame, ray);
    const auto submitted = submit(terrain, snapshot, screen, pose);
    if (foreground) {
        require(!picked && picked.error() == "No visible voxel at that location." && !submitted->selection &&
                    !submitted->reading,
                "an invisible wall reached the inspector");
    } else {
        require(picked && submitted->selection && submitted->reading, picked ? "missing visible pick" : picked.error());
        if (!crossings.empty()) {
            const auto& position = submitted->reading->positionMeters;
            const auto& expected = crossings.front().positionMeters;
            require(position == expected && submitted->reading->material &&
                        submitted->reading->material->point == crossings.front().point,
                    std::format("Inspector at ({}, {}, {}) m, expected ({}, {}, {}) m on S01 point {}",
                                position.coordinateX, position.coordinateY, position.coordinateZ, expected.coordinateX,
                                expected.coordinateY, expected.coordinateZ, crossings.front().point));
        }
    }
}

void checkDelayedEntry() {
    // At a shallow angle a 62 mm offset crosses more than a voxel diagonal along the ray.
    ControlPoints points;
    addBox(points, {-0.5, -0.5, 8}, {0.5, 0.062, 13});
    const auto snapshot = snapshotFor(std::move(points), 1);
    constexpr SDL_Rect screen{0, 0, 1089, 725};
    const engine::camera::FlightState pose{{0, 3.062, 0}, {-1, 0, 0}, {0, 1, 0}, 0, 1};
    LocalTerrainControl terrain;
    terrain.enter({{0, 0.062, 11}, {0, 1, 0}, {}}, screen, true).value();
    const auto frame = submit(terrain, snapshot, screen, pose);
    for (const unsigned row : {518U, 522U, 535U, 540U, 545U, 550U, 555U}) {
        const auto ray = checked(engine::camera::pixelRay(*frame->flight, 543, row));
        const auto result = readLocalTerrainRay(*frame, ray);
        require(result.matter && result.matter->crossings.size() == 2 && result.collision.contact,
                "The shallow entry needs native coverage and a physical slab");
        const auto& crossings = result.matter->crossings;
        const auto& first = crossings.front();
        const auto& wall = *result.collision.contact;
        compare(first.distanceMeters, (0.062 - ray.originMeters.coordinateY) / ray.direction.coordinateY,
                "shallow S01 entry (m)", 1e-10);
        compare(wall.distanceMeters, -ray.originMeters.coordinateY / ray.direction.coordinateY,
                "shallow native entry (m)", 1e-6);
        require(first.entering && wall.face == engine::voxelGrid::VoxelFace::positiveY &&
                    wall.distanceMeters < crossings.back().distanceMeters &&
                    ownsFlightInterface(*frame->flightTerrain, ray, wall, first),
                "The visible wall needs the first interface and its polarity");
        const auto response = readScreen(*frame, 543.5 / screen.w, (row + 0.5) / screen.h);
        require(result.selection.contact && response.at("selection").at("status") == "hit" && terrain.pick(frame, ray),
                std::format("Missed the visible wall at pixel (543, {}), S01 {} m, native {} m", row,
                            first.distanceMeters, wall.distanceMeters));
        const auto picked = submit(terrain, snapshot, screen, pose);
        require(picked->reading && picked->reading->positionMeters == first.positionMeters,
                "The inspector lost the shallow physical entry");
    }
}
} // namespace

void checkFlightGrazing() {
    checkDelayedEntry();
    checkPath(Path::lateral, false, 0.020, {}, 0.105);
    checkPath(Path::lateral, true, 0.020, {0.030}, 0.105);
    checkPath(Path::fromInside, false, 1.020, {0.480, 0.980}, 0.105);
    checkPath(Path::fromInside, true, 1.020, {0.005, 0.480, 0.980}, 0.105);
    checkPath(Path::fromOutside, false, 0, {3.013, 3.5}, 2.5);
    checkPath(Path::fromOutside, true, 0, {2.920, 2.920 + 0.005 / 0.12, 3.013, 3.5}, 2.5);
    checkPath(Path::singleSlab, false, 0, {0.9375, 1.109375}, 0.984375);
}
} // namespace derivean::application::test
