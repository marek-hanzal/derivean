#include "planet/fn/LocalTerrainRay.hpp"

#include "planet/fn/LocalTerrainInterface.hpp"
#include "planet/schema/LocalTerrainFrame.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "terrain-surface/fn/SurfacePage.hpp"
#include "voxel-collision/fn/CollisionCoordinates.hpp"
#include "voxel-collision/service/CollisionSnapshot.hpp"
#include "voxel-grid/fn/VoxelGrid.hpp"
#include "voxel-render/fn/VoxelFaceStorage.hpp"
#include "voxel-render/schema/FlightTerrain.hpp"
#include "voxel-stream/schema/Frame.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::application {
namespace {
namespace collision = engine::voxelCollision;
using engine::voxelView::Ray;

bool intersectBox(const Ray& ray, world::Vector3Double lower, world::Vector3Double upper, double padding, double& entry,
                  double& exit) {
    entry = 0;
    exit = ray.maximumDistanceMeters;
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
        return exit >= entry;
    };
    return clip(lower.coordinateX, upper.coordinateX, ray.originMeters.coordinateX, ray.direction.coordinateX) &&
           clip(lower.coordinateY, upper.coordinateY, ray.originMeters.coordinateY, ray.direction.coordinateY) &&
           clip(lower.coordinateZ, upper.coordinateZ, ray.originMeters.coordinateZ, ray.direction.coordinateZ);
}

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
        if (intersectBox(ray, lower, upper, padding, entry, exit) && exit > entry) {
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

double outwardComponent(engine::voxelGrid::VoxelFace face, world::Vector3Double direction) {
    using engine::voxelGrid::VoxelFace;
    switch (face) {
    case VoxelFace::negativeX:
        return -direction.coordinateX;
    case VoxelFace::positiveX:
        return direction.coordinateX;
    case VoxelFace::negativeY:
        return -direction.coordinateY;
    case VoxelFace::positiveY:
        return direction.coordinateY;
    case VoxelFace::negativeZ:
        return -direction.coordinateZ;
    case VoxelFace::positiveZ:
        return direction.coordinateZ;
    }
    return 0;
}

float projectedDepth(const engine::camera::FlightView& view, double forward, double distance) {
    const double eyeDepth = view.nearMeters + std::max(0., distance) * forward;
    return static_cast<float>((view.nearMeters / eyeDepth) *
                              ((view.farMeters - eyeDepth) / (view.farMeters - view.nearMeters)));
}

bool visibleBoundary(const LocalTerrainFrame& frame, const Ray& ray, double distance, double outward,
                     std::span<const world::SurfaceCrossing> crossings, const auto& ownsBoundary) {
    if (crossings.empty() || crossings.front().distanceMeters > ray.maximumDistanceMeters) {
        return true;
    }
    // Use the same reversed D32 comparison as CompositeFlightVoxel.frag.slang. In particular,
    // a contact rounded just in front of the second surface still fails at equal stored depth.
    const auto& view = *frame.flight;
    const double forward = world::computeDotProduct(ray.direction, view.forward);
    const auto depth = [&](double distanceMeters) {
        return projectedDepth(view, forward, distanceMeters);
    };
    constexpr double diagonalMeters = std::numbers::sqrt3 * engine::voxelGrid::VoxelEdgeMeters;
    if (depth(distance - diagonalMeters) < depth(crossings.front().distanceMeters)) {
        return false;
    }
    const auto& first = crossings.front();
    // A lateral entry behind the only exit can be displaced into the ray even in open space.
    if (first.entering != (outward < 0)) {
        return false;
    }
    const auto opposite = std::ranges::find(crossings, !first.entering, &world::SurfaceCrossing::entering);
    const auto second = opposite == crossings.end() || opposite->distanceMeters > ray.maximumDistanceMeters
                            ? 0.f
                            : depth(opposite->distanceMeters);
    if (depth(distance) <= second) {
        return false;
    }
    // A native wall can precede a thin sheet by less than a diagonal even though
    // the sheet's exit lies farther away. Every crossing needs the published witness.
    return ownsBoundary(first);
}

bool coveredByPage(const LocalTerrainFrame& frame, const Ray& ray, double distance,
                   std::span<const world::SurfaceCrossing> crossings) {
    const auto& view = *frame.flight;
    const auto& terrain = *frame.flightTerrain;
    const double forward = world::computeDotProduct(ray.direction, view.forward);
    const auto selected = projectedDepth(view, forward, distance);
    const std::array direction{ray.direction.coordinateX, ray.direction.coordinateY, ray.direction.coordinateZ};
    constexpr double edge = engine::voxelGrid::VoxelEdgeMeters;
    constexpr double width = edge * engine::terrainDetail::surfacePageEdgeVoxels;
    for (const auto& page : terrain.pages) {
        // Clip the whole page first. A D32 tie still matters because pages are drawn last.
        const auto minimum = engine::voxelGrid::voxelCornerMeters(page.origin);
        const auto maximum = world::addVectors(minimum, {width, width, width});
        double entry, exit;
        if (!intersectBox(ray, minimum, maximum, 0, entry, exit) || projectedDepth(view, forward, entry) < selected) {
            continue;
        }
        const auto relative = world::subtractVectors(ray.originMeters, minimum);
        const std::array origin{relative.coordinateX, relative.coordinateY, relative.coordinateZ};
        const auto& geometry = *page.appearance;
        for (std::size_t index = 0; index < render::faceCount(geometry); ++index) {
            const auto face = render::voxelFaceAt(geometry, index);
            const auto ordinal = face.faceAndMaterial & ((1U << render::VoxelFaceBits) - 1);
            const unsigned axis = ordinal / 2;
            if (axis >= 3 || direction[axis] == 0) {
                continue;
            }
            const bool positive = ordinal % 2;
            const auto& lower = face.lowerCornerMeters;
            const double plane = lower[axis] + (positive ? edge : 0);
            const double along = (plane - origin[axis]) / direction[axis];
            // The page is recorded after native faces with GREATER_OR_EQUAL, including tied D32 values.
            if (along < 0 || along > ray.maximumDistanceMeters || projectedDepth(view, forward, along) < selected) {
                continue;
            }
            const auto inside = [&](unsigned other) {
                const double coordinate = std::fma(direction[other], along, origin[other]);
                return coordinate >= lower[other] && coordinate <= lower[other] + edge;
            };
            const auto owns = [&](const auto& first) {
                const auto slot = face.faceAndMaterial >> render::VoxelFaceBits;
                return ownsFlightInterface(terrain, geometry, slot, ray, first);
            };
            if (inside((axis + 1) % 3) && inside((axis + 2) % 3) &&
                visibleBoundary(frame, ray, along, positive ? direction[axis] : -direction[axis], crossings, owns)) {
                return true;
            }
        }
    }
    return false;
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
    const auto cast = [&](collision::CollisionSurface surface,
                          const collision::CollisionSnapshot::RayContactFilter& accepts = {}) {
        auto reading = frame.terrain->collision->castRay(from, to, surface, accepts);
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
    const auto visible = [&](const collision::CollisionContact& candidate) {
        return visibleBoundary(frame, ray, candidate.distanceMeters, outwardComponent(candidate.face, ray.direction),
                               crossings, [&](const auto& first) {
                                   return ownsFlightInterface(*frame.flightTerrain, ray, candidate, first);
                               });
    };
    if (visible(*result.collision.contact)) {
        result.selection = result.collision;
    } else {
        // A protruding side voxel can hide the actual wall from the raw query. Keep the
        // original segment and let the same collector order every admissible native face.
        result.selection =
            cast(collision::CollisionSurface::matterBoundary, [&](collision::CollisionContact candidate) {
                candidate.distanceMeters += start;
                return visible(candidate);
            });
    }
    if (result.selection.contact && coveredByPage(frame, ray, result.selection.contact->distanceMeters, crossings)) {
        result.selection = {};
    }
    return result;
}
} // namespace derivean::application
