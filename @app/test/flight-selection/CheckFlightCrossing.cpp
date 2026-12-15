#include "FlightSelectionControls.hpp"
#include "camera/fn/FlightProjection.hpp"
#include "planet/fn/LocalTerrainInterface.hpp"
#include "voxel-collision/service/CollisionSnapshot.hpp"
#include "voxel-stream/schema/Frame.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <cmath>

namespace derivean::application::test {
namespace {
using engine::test::compare;
using engine::test::require;
using engine::test::terrainChecks::checked;
using engine::voxelGrid::VoxelFace;
using world::Vector3Double;

constexpr SDL_Rect screen{0, 0, 1089, 725};

void checkCrossing(bool corner, double offset) {
    engine::test::terrainChecks::ControlPoints points;
    engine::camera::FlightState pose;
    if (corner) {
        // A ray entering the front just below the top has its first native step on the top.
        engine::test::terrainChecks::addBox(points, {-0.5, -0.5, 8}, {0.5, 0.062, 13});
        pose = {{offset, 1.861, 0}, {-1, 0, 0}, {0, 1, 0}, -std::asin(9. / 41), 1};
    } else {
        // The clipped entrance leaves a +X exit ahead of another +Z step of the same volume.
        const world::MaterialVolume support{{Vector3Double{-14, -2513.3 / 420, 48},
                                             Vector3Double{14, 2686.7 / 420, -48}, Vector3Double{-20, -953.3 / 420, 0},
                                             Vector3Double{0, -20, 0}}};
        points.push_back(engine::test::voxelControl::uniformMatter(support, 0));
        pose = {{-0.87375, 0.0625, 0.4240625}, {0, -1, 0}, {0, 0, 1}, -std::asin(0.6), 1};
    }
    const auto snapshot = snapshotFor(std::move(points), 1);
    LocalTerrainControl terrain;
    terrain.enter({{0, 0, 1}, {0, 0, 1}, {}}, screen, true).value();
    const auto frame = submit(terrain, snapshot, screen, pose);
    const auto ray = checked(engine::camera::pixelRay(*frame->flight, 544, 362));
    const auto result = checkPixel(terrain, frame, corner);
    require(result.matter && result.matter->crossings.size() == 2 && result.collision.contact, "missing edge control");
    const auto& first = result.matter->crossings.front();
    const auto& hit = *result.collision.contact;
    require(first.entering && ownsFlightInterface(*frame->flightTerrain, ray, hit, first) &&
                hit.face == (corner ? VoxelFace::positiveY : VoxelFace::positiveX),
            "unexpected first native step");
    compare(first.distanceMeters, corner ? 8.2 - frame->flight->nearMeters : 0.0078125, "first interface (m)", 1e-10);
    compare(hit.distanceMeters, corner ? 1.861 * 41 / 9 - frame->flight->nearMeters : 1.0765625,
            "first native step (m)", 1e-6);
    if (!corner) {
        const auto end = world::addVectors(ray.originMeters, world::scaleVector(ray.direction, 1.8));
        const auto later = frame->terrain->collision->castRay(
            ray.originMeters, end, engine::voxelCollision::CollisionSurface::matterBoundary, [](const auto& candidate) {
                return candidate.face == VoxelFace::positiveZ;
            });
        require(later.contact && ownsFlightInterface(*frame->flightTerrain, ray, *later.contact, first) &&
                    later.contact->distanceMeters < result.matter->crossings.back().distanceMeters,
                "missing later same-owner entry");
        compare(later.contact->distanceMeters, 1.1078125, "reentry (m)", 1e-6);
    }
}
} // namespace

void checkFlightCrossing() {
    checkCrossing(false, 0);
    for (double offset : {0., -0.015625, 0.015625}) {
        checkCrossing(true, offset);
    }
}
} // namespace derivean::application::test
