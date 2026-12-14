#include "voxel-terrain/GeometryEvidence.hpp"
#include "voxel-terrain/TerrainImage.hpp"

#include "surface-height/fn/SurfaceHeight.hpp"
#include "voxel-collision/service/CollisionSnapshot.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

#include <cmath>
#include <cstdio>

namespace derivean::application::test::voxelTerrain {

void checkOverhangPassage(const world::MatterView& matter, const engine::voxelCollision::CollisionSnapshot& shapes,
                          double heightOffsetMeters, double imageGapMeters) {
    namespace collision = engine::voxelCollision;
    namespace grid = engine::voxelGrid;
    constexpr double halfGapMeters = 0.25;
    constexpr double collisionToleranceMeters = 4e-6;
    const world::Vector3Double center{0.5, 0.546875, heightOffsetMeters + 0.5};
    double physicalGapMeters = 0;
    double collisionGapMeters = 0;
    for (const int vertical : {-1, 1}) {
        const world::Vector3Double direction{0, 0, static_cast<double>(vertical)};
        const auto boundary = checked(world::readSurfaceRay(matter, center, direction));
        require(!boundary.crossings.empty() && boundary.crossings.front().entering,
                "S01 physical gap boundary missing");
        const double physicalDistanceMeters = boundary.crossings.front().distanceMeters;
        requireNear(physicalDistanceMeters, halfGapMeters, 1e-13, "physical overhang half-gap (m)");
        const auto end = world::addVectors(center, world::scaleVector(direction, 0.375));
        const auto hit = shapes.castRay(center, end, collision::CollisionSurface::verifiedSupport);
        require(hit.status == collision::CollisionStatus::hit && hit.contact && hit.contact->hasVerifiedSupport &&
                    hit.contact->face == (vertical > 0 ? grid::VoxelFace::negativeZ : grid::VoxelFace::positiveZ),
                "Jolt support ray missed the prescribed overhang boundary");
        requireNear(hit.contact->distanceMeters, halfGapMeters, collisionToleranceMeters, "Jolt overhang half-gap (m)");
        collisionGapMeters += hit.contact->distanceMeters;
        physicalGapMeters += physicalDistanceMeters;
    }

    const world::Vector3Double start{-0.5, center.coordinateY, center.coordinateZ};
    const world::Vector3Double end{1.5, center.coordinateY, center.coordinateZ};
    const auto clears = shapes.castSupportSphere(start, end, 0.2);
    require(clears.status == collision::CollisionStatus::clear && !clears.contact,
            "a sphere of radius 0.2 m must clear the full 0.50 m opening");
    constexpr double blockedRadiusMeters = 0.3;
    const auto blocked = shapes.castSupportSphere(start, end, blockedRadiusMeters);
    require(blocked.status == collision::CollisionStatus::hit && blocked.contact && blocked.contact->hasVerifiedSupport,
            "a sphere of radius 0.3 m must hit the prescribed supported lip");
    // At first contact the lip and sphere center are separated vertically by 0.25 m. The existing S09b
    // sweep allowance covers Jolt's 21-bit vertex codec and float sweep arithmetic at this scale.
    const double expectedTravelMeters =
        -start.coordinateX - std::sqrt(blockedRadiusMeters * blockedRadiusMeters - halfGapMeters * halfGapMeters);
    requireNear(blocked.contact->distanceMeters, expectedTravelMeters, collisionToleranceMeters,
                "Jolt travel to supported overhang lip (m)");
    requireNear(collisionGapMeters, imageGapMeters, 2 * collisionToleranceMeters, "Metal to Jolt overhang opening (m)");
    std::printf("[voxel-terrain] passage at base Z %.1f m | physical gap %.9f m | Jolt %.9f m | GPU %.9f m | "
                "radius 0.2 m clears | radius 0.3 m hits after %.9f m (analytic %.9f m)\n",
                heightOffsetMeters, physicalGapMeters, collisionGapMeters, imageGapMeters,
                blocked.contact->distanceMeters, expectedTravelMeters);
}

} // namespace derivean::application::test::voxelTerrain
