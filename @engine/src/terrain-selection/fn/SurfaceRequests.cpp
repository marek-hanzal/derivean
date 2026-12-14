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
// At 24 bytes per address, bound the raw request list (including duplicates) to 3 MiB.
// The stream separately budgets completed products. Overflow keeps the complete exterior.
constexpr std::size_t maximumRawRequests = 131072;
using Polygon = std::vector<world::Vector3Double>;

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
                if (selection.surfaceTiles.size() == maximumRawRequests) {
                    selection.surfaceTileBudgetExceeded = true;
                    selection.surfaceTiles.clear();
                    return;
                }
                selection.surfaceTiles.push_back(
                    {column * surfaceEdgeVoxels, row * surfaceEdgeVoxels, layer * surfaceEdgeVoxels});
            }
        }
    }
}

void prioritizeTiles(Selection& selection, world::Vector3Double eyeMeters) {
    auto& tiles = selection.surfaceTiles;
    std::ranges::sort(tiles);
    tiles.erase(std::unique(tiles.begin(), tiles.end()), tiles.end());
    const auto priority = [eyeMeters](voxelGrid::VoxelIndex index) {
        const auto lower = voxelGrid::voxelCornerMeters(index);
        constexpr auto half = sideMeters / 2;
        const auto center = world::addVectors(lower, {half, half, half});
        return std::pair{world::computeVectorLengthSquared(world::subtractVectors(center, eyeMeters)), index};
    };
    std::ranges::sort(tiles, {}, priority);
}
} // namespace derivean::engine::terrainDetail
