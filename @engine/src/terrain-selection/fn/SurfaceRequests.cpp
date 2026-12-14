#include "terrain-selection/fn/SurfaceRequests.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "terrain-selection/fn/Visibility.hpp"
#include "terrain-surface/fn/BuildSurfaceTile.hpp"
#include "voxel-grid/fn/VoxelGrid.hpp"
#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::engine::terrainDetail {
namespace {
constexpr double sideMeters = surfaceEdgeVoxels * voxelGrid::VoxelEdgeMeters;
constexpr double paddingMeters = std::numbers::sqrt3 * voxelGrid::VoxelEdgeMeters;
// Retain up to 3 MiB of distinct addresses. A second 3 MiB of scratch gives every
// successful compaction room for at least one full batch, even at the distinct limit.
constexpr std::size_t maximumDistinctTiles = 131072;

void compact(Selection& selection) {
    auto& tiles = selection.surfaceTiles;
    std::ranges::sort(tiles);
    tiles.erase(std::unique(tiles.begin(), tiles.end()), tiles.end());
    if (tiles.size() > maximumDistinctTiles) {
        selection.surfaceTileBudgetExceeded = true;
        tiles.clear();
    }
}

using Polygon = std::vector<world::Vector3Double>;

world::Vector3Double relativeCenter(voxelGrid::VoxelIndex index, world::Vector3Double eyeMeters) {
    constexpr auto half = sideMeters / 2;
    const auto center = world::addVectors(voxelGrid::voxelCornerMeters(index), {half, half, half});
    return world::subtractVectors(center, eyeMeters);
}

// For world axis i the perspective derivative has numerator |z e_i - w_i p|,
// with p relative to the eye, forward w and depth z. Use all three world axes.
double maximumNumerator(world::Vector3Double center, world::Vector3Double forward, double depth) {
    const double squared = world::computeVectorLengthSquared(center);
    double maximum = 0;
    for (auto axis : world::coordinateAxes) {
        const double component = forward.*axis;
        const double correction = component * (component * squared - 2 * depth * (center.*axis));
        maximum = std::max(maximum, depth * depth + correction);
    }
    return std::sqrt(maximum);
}

bool resolvable(const Visibility& view, voxelGrid::VoxelIndex index) {
    const auto center = relativeCenter(index, view.eyeMeters);
    const auto forward = view.planes[4].inward;
    const double depth = world::computeDotProduct(center, forward);
    const double nearest = depth - view.tileHalfDepthMeters;
    if (nearest <= 0) {
        return true;
    }
    constexpr double radius = std::numbers::sqrt2 * sideMeters / 2;
    // Leave room for the 1e-10 basis tolerance and finite precision at planetary origins.
    constexpr auto projectionGuard = 1. + 1.e-8;
    const auto scale = view.focalLengthPixels * voxelGrid::VoxelEdgeMeters * projectionGuard;
    const auto maximum = maximumNumerator(center, forward, depth);
    if (scale * maximum >= depth * depth) {
        return true;
    }
    // The numerator annihilates axis i, so a transverse square bounds its variation.
    if (scale * (maximum + radius) < nearest * nearest) {
        return false;
    }

    // Only boundary tiles need the tighter test. The numerator is convex in p.
    // The tangent d (2 z - d) at centre depth d bounds z² from below everywhere.
    // If all eight corners pass, every edge within this tile projects below a pixel.
    constexpr double half = sideMeters / 2;
    for (const auto horizontal : {-half, half}) {
        for (const auto vertical : {-half, half}) {
            for (const auto layer : {-half, half}) {
                const auto corner = world::addVectors(center, {horizontal, vertical, layer});
                const auto distance = world::computeDotProduct(corner, forward);
                if (scale * maximumNumerator(corner, forward, distance) >= depth * (2 * distance - depth)) {
                    return true;
                }
            }
        }
    }
    return false;
}

std::pair<std::int64_t, std::int64_t> range(std::span<const world::Vector3Double> polygon, std::size_t axis,
                                            world::Vector3Double eye) {
    const auto coordinate = world::coordinateAxes[axis];
    const auto [low, high] = std::ranges::minmax_element(polygon, {}, coordinate);
    return {
        static_cast<std::int64_t>(std::floor((eye.*coordinate + (*low).*coordinate - paddingMeters) / sideMeters)),
        static_cast<std::int64_t>(std::floor((eye.*coordinate + (*high).*coordinate + paddingMeters) / sideMeters))};
}

Polygon slab(std::span<const world::Vector3Double> polygon, std::size_t axis, std::int64_t tile,
             world::Vector3Double eye) {
    const auto coordinate = world::coordinateAxes[axis];
    world::Vector3Double inward;
    inward.*coordinate = 1;
    const auto lower = static_cast<double>(tile) * sideMeters - eye.*coordinate;
    const std::array planes{VisibilityPlane{inward, paddingMeters - lower},
                            VisibilityPlane{world::scaleVector(inward, -1.), lower + sideMeters + paddingMeters}};
    return clipForSelection({polygon.begin(), polygon.end()}, planes);
}
} // namespace

void requestSurfaceTiles(Selection& selection, const Visibility& view, std::span<const world::Vector3Double> polygon) {
    if (polygon.empty() || selection.surfaceTileBudgetExceeded) {
        return;
    }
    // Sweep each visible convex patch through XYZ slabs. The one-diagonal expansion admits
    // the owner of any visible S09b face. Never fill gaps between unrelated patches.
    const auto [firstColumn, lastColumn] = range(polygon, 0, view.eyeMeters);
    for (auto column = firstColumn; column <= lastColumn; ++column) {
        const auto stripe = slab(polygon, 0, column, view.eyeMeters);
        if (stripe.empty()) {
            continue;
        }
        const auto [firstRow, lastRow] = range(stripe, 1, view.eyeMeters);
        for (auto row = firstRow; row <= lastRow; ++row) {
            const auto part = slab(stripe, 1, row, view.eyeMeters);
            if (part.empty()) {
                continue;
            }
            const auto [firstLayer, lastLayer] = range(part, 2, view.eyeMeters);
            for (auto layer = firstLayer; layer <= lastLayer; ++layer) {
                const voxelGrid::VoxelIndex lower{column * surfaceEdgeVoxels, row * surfaceEdgeVoxels,
                                                  layer * surfaceEdgeVoxels};
                if (!resolvable(view, lower)) {
                    continue;
                }
                selection.surfaceTiles.push_back(lower);
                if (selection.surfaceTiles.size() == 2 * maximumDistinctTiles) {
                    compact(selection);
                    if (selection.surfaceTileBudgetExceeded) {
                        return;
                    }
                }
            }
        }
    }
}

void prioritizeTiles(Selection& selection, world::Vector3Double eyeMeters) {
    compact(selection);
    const auto priority = [eyeMeters](voxelGrid::VoxelIndex index) {
        return std::pair{world::computeVectorLengthSquared(relativeCenter(index, eyeMeters)), index};
    };
    std::ranges::sort(selection.surfaceTiles, {}, priority);
}
} // namespace derivean::engine::terrainDetail
