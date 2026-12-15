#include "terrain-selection/fn/SurfaceRequests.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "terrain-selection/fn/Visibility.hpp"
#include "terrain-surface/fn/BuildSurfaceTile.hpp"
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

world::Vector3Double relativeCenter(voxelGrid::VoxelIndex index, world::Vector3Double eyeMeters) {
    const auto center = [](std::int64_t lower) {
        return (static_cast<double>(lower) + surfaceEdgeVoxels / 2.) * voxelGrid::VoxelEdgeMeters;
    };
    return {center(index.coordinateX) - eyeMeters.coordinateX, center(index.coordinateY) - eyeMeters.coordinateY,
            center(index.coordinateZ) - eyeMeters.coordinateZ};
}

bool resolvable(const Visibility& view, voxelGrid::VoxelIndex lower) {
    const auto center = relativeCenter(lower, view.eyeMeters);
    const auto forward = view.planes[4].inward;
    const double depth = world::computeDotProduct(center, forward);
    if (depth <= 0) {
        return true;
    }
    // The numerator is convex in p. The tangent d (2 z - d) at centre depth d bounds z²
    // from below. Test the eight corners with a guard for the camera basis and planetary origins.
    const auto factor = depth / (view.focalLengthPixels * voxelGrid::VoxelEdgeMeters * (1. + 1.e-8));
    constexpr double half = sideMeters / 2;
    for (unsigned index = 0; index < 8; ++index) {
        const auto corner = world::addVectors(
            center, {index & 1U ? half : -half, index & 2U ? half : -half, index & 4U ? half : -half});
        const auto distance = world::computeDotProduct(corner, forward);
        const auto limit = factor * (2 * distance - depth);
        if (limit <= 0) {
            return true;
        }
        // Compare |z e_i - w_i p|² with the squared tangent, for each world axis i.
        const auto squared = world::computeVectorLengthSquared(corner);
        for (auto axis : world::coordinateAxes) {
            const auto component = forward.*axis;
            if (distance * distance + component * (component * squared - 2 * distance * (corner.*axis)) >=
                limit * limit) {
                return true;
            }
        }
    }
    return false;
}

// A clipped convex patch needs at most three slab sweeps along any branch.
// Narrow the next range after each cut, so gaps between layers remain empty.
void sweep(Selection& selection, const Visibility& view, std::span<const world::Vector3Double> polygon,
           std::size_t axis, voxelGrid::VoxelIndex lower) {
    constexpr std::array addresses{&voxelGrid::VoxelIndex::coordinateX, &voxelGrid::VoxelIndex::coordinateY,
                                   &voxelGrid::VoxelIndex::coordinateZ};
    const auto coordinate = world::coordinateAxes[axis];
    const auto eye = view.eyeMeters.*coordinate;
    const auto [low, high] = std::ranges::minmax_element(polygon, {}, coordinate);
    const auto first = static_cast<std::int64_t>(std::floor((eye + (*low).*coordinate - paddingMeters) / sideMeters));
    const auto last = static_cast<std::int64_t>(std::floor((eye + (*high).*coordinate + paddingMeters) / sideMeters));
    world::Vector3Double inward;
    inward.*coordinate = 1;
    for (auto tile = first; tile <= last && !selection.surfaceTileBudgetExceeded; ++tile) {
        lower.*addresses[axis] = tile * surfaceEdgeVoxels;
        if (axis < 2) {
            const auto start = static_cast<double>(tile) * sideMeters - eye;
            const std::array planes{
                VisibilityPlane{inward, paddingMeters - start},
                VisibilityPlane{world::scaleVector(inward, -1.), start + sideMeters + paddingMeters}};
            const auto cut = clipForSelection({polygon.begin(), polygon.end()}, planes);
            if (!cut.empty()) {
                sweep(selection, view, cut, axis + 1, lower);
            }
        } else if (resolvable(view, lower)) {
            selection.surfaceTiles.push_back(lower);
            if (selection.surfaceTiles.size() == 2 * maximumDistinctTiles) {
                compact(selection);
            }
        }
    }
}
} // namespace

void requestSurfaceTiles(Selection& selection, const Visibility& view, std::span<const world::Vector3Double> polygon) {
    if (!polygon.empty() && !selection.surfaceTileBudgetExceeded) {
        sweep(selection, view, polygon, 0, {});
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
