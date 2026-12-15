#include "flight-clearance/fn/MatterClearance.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include "voxel-grid/constant/VoxelScale.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

namespace derivean::engine::flightClearance {
namespace {
using voxelCollision::CollisionStatus;
using world::Vector3Double;

// Eberly §§2,4 (credits.md). The swept cube has the three grid directions and the travel vector as
// generators. A gap on any axis suffices. Project all four actual corners even for a rounded face normal.
double separation(const world::MaterialVolume& volume, Vector3Double start, Vector3Double end, double limit) {
    const auto travel = world::subtractVectors(end, start);
    const auto& corners = volume.cornersMeters;
    double gap = 0;
    const auto separates = [&](Vector3Double axis) {
        const double scale = std::abs(axis.coordinateX) + std::abs(axis.coordinateY) + std::abs(axis.coordinateZ);
        if (!std::isnormal(scale)) {
            return false;
        }
        const double extent = world::computeDotProduct(axis, travel);
        double lower = std::numeric_limits<double>::infinity();
        double upper = -lower;
        for (const auto corner : corners) {
            const double projection = world::computeDotProduct(axis, world::subtractVectors(corner, start));
            lower = std::min(lower, projection);
            upper = std::max(upper, projection);
        }
        const double distance = std::max(lower - std::max(0., extent), std::min(0., extent) - upper);
        gap = std::max(gap, distance / scale);
        return gap > limit;
    };
    constexpr std::array<Vector3Double, 3> axes{{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}};
    for (const auto axis : axes) {
        if (separates(axis) || separates(world::computeCrossProduct(axis, travel))) {
            return gap;
        }
    }
    for (const auto& plane : world::volumePlanes(volume)) {
        if (separates(plane.inward)) {
            return gap;
        }
    }
    for (std::size_t first = 0; first < corners.size(); ++first) {
        for (std::size_t second = first + 1; second < corners.size(); ++second) {
            const auto edge = world::subtractVectors(corners[first], corners[second]);
            for (const auto axis : {axes[0], axes[1], axes[2], travel}) {
                if (separates(world::computeCrossProduct(edge, axis))) {
                    return gap;
                }
            }
        }
    }
    return gap;
}
} // namespace

CollisionStatus matterClearance(const world::MatterSnapshot& matter, Vector3Double start, Vector3Double end,
                                double halfWidthMeters, double nativeReserveMeters) {
    // At the camera coordinate limit (2^30 m) this reserves 128 binary64 spacings for subtraction,
    // projections, radius comparison and the sampled camera endpoints. See docs/voxel-collision.md.
    halfWidthMeters += 0x1p-15;
    const double limit = halfWidthMeters + voxelGrid::VoxelEdgeMeters + nativeReserveMeters;
    world::SpaceBox bounds;
    for (const auto component : world::coordinateAxes) {
        bounds.lowerMeters.*component = std::min(start.*component, end.*component) - limit;
        bounds.upperMeters.*component = std::max(start.*component, end.*component) + limit;
    }
    auto status = CollisionStatus::clear;
    for (const auto point : world::closedCandidates(matter, world::closedIndexSearch(bounds))) {
        const auto& volume = matter.fields->extents[point];
        const double gap = separation(volume, start, end, limit);
        if (gap <= halfWidthMeters) {
            return CollisionStatus::hit;
        }
        if (gap <= limit) {
            status = CollisionStatus::unavailable;
        }
    }
    return status;
}
} // namespace derivean::engine::flightClearance
