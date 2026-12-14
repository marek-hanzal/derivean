#include "planet/fn/LocalTerrainRay.hpp"

#include "planet/schema/LocalTerrainFrame.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "voxel-collision/fn/CollisionCoordinates.hpp"
#include "voxel-collision/service/CollisionSnapshot.hpp"
#include "voxel-stream/schema/Frame.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::application {
namespace {
namespace collision = engine::voxelCollision;
using engine::voxelView::Ray;

bool clipSegment(const engine::voxelStream::Frame& terrain, const Ray& ray, double& start, double& end) {
    // All region boxes fit the collision snapshot's shape limit. Extend each slab by one cell so
    // closed faces on the outermost boundary and grazing rays remain inside a nonzero Jolt segment.
    constexpr double padding = engine::voxelGrid::VoxelEdgeMeters;
    static_assert(collision::MaximumShapeCoordinateMeters + padding < collision::MaximumQueryCoordinateMeters);
    start = ray.maximumDistanceMeters;
    end = 0;
    for (const auto& region : terrain.regions) {
        if (!region.product || !region.product->geometry) {
            continue;
        }
        const auto box = region.product->geometry->box;
        const auto lower = engine::voxelGrid::voxelCornerMeters(box.lower);
        const auto upper = engine::voxelGrid::voxelCornerMeters(box.upper);
        double entry = 0;
        double exit = ray.maximumDistanceMeters;
        const auto clip = [&](double minimum, double maximum, double origin, double direction) {
            const double nearSide = (minimum - origin) - padding;
            const double farSide = (maximum - origin) + padding;
            if (direction == 0) {
                return nearSide <= 0 && farSide >= 0;
            }
            const double first = nearSide / direction;
            const double last = farSide / direction;
            entry = std::max(entry, std::min(first, last));
            exit = std::min(exit, std::max(first, last));
            return exit > entry;
        };
        if (clip(lower.coordinateX, upper.coordinateX, ray.originMeters.coordinateX, ray.direction.coordinateX) &&
            clip(lower.coordinateY, upper.coordinateY, ray.originMeters.coordinateY, ray.direction.coordinateY) &&
            clip(lower.coordinateZ, upper.coordinateZ, ray.originMeters.coordinateZ, ray.direction.coordinateZ)) {
            start = std::min(start, entry);
            end = std::max(end, exit);
        }
    }
    return start < end;
}

world::Vector3Double pointAlong(const Ray& ray, double distance) {
    return {std::fma(ray.direction.coordinateX, distance, ray.originMeters.coordinateX),
            std::fma(ray.direction.coordinateY, distance, ray.originMeters.coordinateY),
            std::fma(ray.direction.coordinateZ, distance, ray.originMeters.coordinateZ)};
}

bool visibleBoundary(const engine::camera::FlightView& view, const Ray& ray, double contactDistanceMeters,
                     std::span<const world::SurfaceCrossing> crossings) {
    if (crossings.empty() || crossings.front().distanceMeters > ray.maximumDistanceMeters) {
        return true;
    }
    // Use the same reversed D32 comparison as CompositeFlightVoxel.frag.slang. In particular,
    // a contact rounded just in front of the second surface still fails at equal stored depth.
    const double forward = world::computeDotProduct(ray.direction, view.forward);
    const auto depth = [&](double distance) {
        const double eyeDepth = view.nearMeters + std::max(0., distance) * forward;
        return static_cast<float>((view.nearMeters / eyeDepth) *
                                  ((view.farMeters - eyeDepth) / (view.farMeters - view.nearMeters)));
    };
    constexpr double diagonalMeters = std::numbers::sqrt3 * engine::voxelGrid::VoxelEdgeMeters;
    return depth(contactDistanceMeters - diagonalMeters) >= depth(crossings.front().distanceMeters) &&
           (crossings.size() == 1 || crossings[1].distanceMeters > ray.maximumDistanceMeters ||
            depth(contactDistanceMeters) > depth(crossings[1].distanceMeters));
}
} // namespace

LocalTerrainRayReading readLocalTerrainRay(const LocalTerrainFrame& frame, const Ray& ray) {
    LocalTerrainRayReading result;
    result.matter = world::readSurfaceRay(frame.snapshot->sample->matter, ray.originMeters, ray.direction);
    if (!frame.terrain || !frame.terrain->collision) {
        return result;
    }
    double start = 0;
    double end = ray.maximumDistanceMeters;
    if (frame.flight && !clipSegment(*frame.terrain, ray, start, end)) {
        return result;
    }
    result.nativeMinimumDistanceMeters = start;
    result.nativeMaximumDistanceMeters = end;
    const auto from = pointAlong(ray, start);
    const auto to = frame.flight ? pointAlong(ray, end)
                                 : world::addVectors(ray.originMeters, world::scaleVector(ray.direction, end));
    const auto cast = [&](collision::CollisionSurface surface) {
        auto reading = frame.terrain->collision->castRay(from, to, surface);
        if (reading.contact) {
            reading.contact->distanceMeters += start;
        } else if (reading.status == collision::CollisionStatus::clear &&
                   (start > 0 || end < ray.maximumDistanceMeters)) {
            // A covered miss on a subsegment cannot establish clearance over the original camera ray.
            reading.status = collision::CollisionStatus::unavailable;
        }
        return reading;
    };
    result.collision = cast(collision::CollisionSurface::matterBoundary);
    result.support = cast(collision::CollisionSurface::verifiedSupport);
    if (!frame.flight || !result.collision.contact ||
        (result.matter &&
         visibleBoundary(*frame.flight, ray, result.collision.contact->distanceMeters, result.matter->crossings))) {
        result.selection = result.collision;
    }
    return result;
}
} // namespace derivean::application
