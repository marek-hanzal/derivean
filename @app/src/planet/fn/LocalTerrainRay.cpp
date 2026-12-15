#include "planet/fn/LocalTerrainRay.hpp"

#include "planet-run/fn/DescribeRevision.hpp"
#include "planet/fn/LocalTerrainBounds.hpp"
#include "planet/fn/LocalTerrainVisibility.hpp"
#include "planet/schema/LocalTerrainFrame.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "voxel-collision/fn/CollisionCoordinates.hpp"
#include "voxel-collision/service/CollisionSnapshot.hpp"
#include "voxel-grid/fn/VoxelGrid.hpp"
#include "voxel-render/schema/FlightTerrain.hpp"
#include "voxel-stream/schema/Frame.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <cmath>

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
        double entry, exit;
        if (intersectLocalTerrainBox(ray, lower, upper, padding, entry, exit) && exit > entry) {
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

} // namespace

bool hasFlightImage(const LocalTerrainFrame& local) {
    // Exterior coverage can be complete beyond the reach of all native voxel and collision products.
    if (!local.flight || !local.flightTerrain || !local.snapshot || local.projection) {
        return false;
    }
    const auto& revision = local.flight->revision;
    return revision == engine::planetRun::describeRevision(*local.snapshot) &&
           revision == local.flightTerrain->revision && local.flightTerrain->native == local.appearance &&
           static_cast<bool>(local.terrain) == static_cast<bool>(local.appearance) &&
           (!local.terrain || revision == local.terrain->source.revision);
}

LocalTerrainRayReading readLocalTerrainRay(const LocalTerrainFrame& frame, const Ray& ray) {
    LocalTerrainRayReading result;
    result.matter = world::readSurfaceRay(frame.snapshot->sample->matter, ray.originMeters, ray.direction);
    const auto& terrain = frame.fullFlight ? frame.fullFlight->terrain : frame.terrain;
    if (!terrain || !terrain->collision) {
        return result;
    }
    double start = 0;
    double end = ray.maximumDistanceMeters;
    if (frame.flight && !clipSegment(*terrain, ray, start, end)) {
        return result;
    }
    result.nativeMinimumDistanceMeters = start;
    result.nativeMaximumDistanceMeters = end;
    const auto from = pointAlong(ray, start);
    const auto to = frame.flight ? pointAlong(ray, end)
                                 : world::addVectors(ray.originMeters, world::scaleVector(ray.direction, end));
    const auto cast = [&](collision::CollisionSurface surface,
                          const collision::CollisionSnapshot::RayContactFilter& accepts = {}) {
        auto reading = terrain->collision->castRay(from, to, surface, accepts);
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
    if (frame.flight && (!frame.flightTerrain || !frame.flightTerrain->native)) {
        return result;
    }
    if (!frame.flight || !result.collision.contact) {
        result.selection = result.collision;
        return result;
    }
    if (!result.matter) {
        return result;
    }
    const auto& crossings = result.matter->crossings;
    const auto matches = [&](const collision::CollisionContact& candidate) {
        return matchesFlightLayer(frame, ray, candidate, crossings);
    };
    if (matches(*result.collision.contact)) {
        result.selection = result.collision;
    } else {
        // A protruding side voxel can hide the actual wall from the raw query. Keep the
        // original segment and let the same collector order every admissible native face.
        result.selection =
            cast(collision::CollisionSurface::matterBoundary, [&](collision::CollisionContact candidate) {
                candidate.distanceMeters += start;
                return matches(candidate);
            });
    }
    if (!result.selection.contact) {
        return result;
    }
    const auto& nearest = *result.selection.contact;
    if (!crossings.empty() && crossings.front().distanceMeters <= ray.maximumDistanceMeters) {
        // Only after finding the closest wall of the first physical layer can we test its sense.
        // An earlier same-source exit cannot be skipped to reach a later entrance. A D32 tie
        // with another opposite face also leaves the exterior visible.
        const auto& first = crossings.front();
        const auto blocks = [&](collision::CollisionContact other) {
            other.distanceMeters += start;
            return blocksFlightDepth(frame, ray, nearest.distanceMeters, other, first);
        };
        if (opposesFlightEntry(ray, nearest, first) ||
            cast(collision::CollisionSurface::matterBoundary, blocks).contact) {
            result.selection = {};
            return result;
        }
    }
    if (coveredByFlightPage(frame, ray, nearest.distanceMeters, crossings)) {
        result.selection = {};
    }
    return result;
}
} // namespace derivean::application
