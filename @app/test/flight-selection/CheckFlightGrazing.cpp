#include "FlightSelectionControls.hpp"
#include "camera/fn/FlightProjection.hpp"
#include "planet/fn/LocalTerrainInterface.hpp"
#include "voxel-collision/service/CollisionSnapshot.hpp"
#include "voxel-grid/fn/VoxelGrid.hpp"
#include "voxel-stream/schema/Frame.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <cmath>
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
    const auto result = checkPixel(terrain, frame, !foreground);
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
}

void checkOppositeWall() {
    // Match FlightCandidate::checkOppositeWall. Both directions encounter the same +Z step
    // of one physical point. Only the ray entering through its sloped face can see the step.
    using world::Vector3Double;
    const world::MaterialVolume support{{Vector3Double{-2.734375, -25, 9.375}, Vector3Double{-2.734375, 25, 9.375},
                                         Vector3Double{1.75, 0, -6}, Vector3Double{-2.734375, 0, -20}}};
    const auto snapshot = snapshotFor({engine::test::voxelControl::uniformMatter(support, 0)}, 1);
    constexpr SDL_Rect screen{0, 0, 1089, 725};
    LocalTerrainControl terrain;
    terrain.enter({{0, 0, 1}, {0, 0, 1}, {}}, screen, true).value();
    for (const bool slope : {true, false}) {
        const Vector3Double eye =
            slope ? Vector3Double{0.425, 0.0625, 0.05} : Vector3Double{-2.753125, 0.0625, 1.83359375};
        const engine::camera::FlightState pose{eye, {0, slope ? 1. : -1., 0}, {0, 0, 1}, -std::asin(0.6), 1};
        const auto frame = submit(terrain, snapshot, screen, pose);
        const auto ray = checked(engine::camera::pixelRay(*frame->flight, 544, 362));
        const auto result = checkPixel(terrain, frame, slope);
        require(result.matter && result.matter->crossings.size() == 2 && result.collision.contact,
                "Missing S01 or raw Jolt contact for the opposing faces");
        const auto& first = result.matter->crossings.front();
        const auto& exit = result.matter->crossings.back();
        const auto end = world::addVectors(ray.originMeters, world::scaleVector(ray.direction, slope ? 0.64 : 3.65));
        const auto step = frame->terrain->collision->castRay(
            ray.originMeters, end, engine::voxelCollision::CollisionSurface::matterBoundary, [](const auto& candidate) {
                return candidate.face == engine::voxelGrid::VoxelFace::positiveZ;
            });
        require(step.contact.has_value(), "Missing the +Z step");
        const auto& wall = *step.contact;
        compare(result.collision.contact->distanceMeters, slope ? 0.484375 : 3.42578125, "unfiltered Jolt (m)", 1e-6);
        require(first.point == 0 && exit.point == 0 && first.entering && !exit.entering &&
                    wall.face == engine::voxelGrid::VoxelFace::positiveZ &&
                    wall.voxel == engine::voxelGrid::VoxelIndex{0, 0, -3} &&
                    ownsFlightInterface(*frame->flightTerrain, ray, wall, first),
                "Both steps must match the same physical volume and polarity");
        compare(wall.distanceMeters, slope ? 0.484375 : 3.45703125, "same-owner wall (m)", 1e-6);
        if (!slope) {
            compare(first.distanceMeters, 0.0078125, "clipped voxel entry (m)", 1e-10);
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
        const auto result = checkPixel(terrain, frame, true, 543, row);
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
    }
}
} // namespace

void checkFlightGrazing() {
    checkFlightCrossing();
    checkOppositeWall();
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
