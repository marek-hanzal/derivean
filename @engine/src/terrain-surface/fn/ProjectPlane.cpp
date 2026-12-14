#include "terrain-surface/fn/ProjectPlane.hpp"
#include "local-intersection/fn/ClipConvexVolume.hpp"
#include "local-intersection/fn/IntersectLocalMatter.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "terrain-surface/fn/BuildSurfaceTile.hpp"
#include "terrain-surface/fn/SurfaceVolumePoint.hpp"
#include "voxel-grid/fn/VoxelBoxLayout.hpp"
#include "voxel-grid/fn/VoxelGrid.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <optional>

namespace derivean::engine::terrainDetail {
namespace {
constexpr int edge = static_cast<int>(surfaceEdgeVoxels);
constexpr double width = voxelGrid::VoxelEdgeMeters;
constexpr double diagonalScale = 3 * (edge + 1) * width;

// The local S01 coefficients are divided by the largest exact normal component, hence |component| <= 1.
// Allow for their conversion, the translated offset and the three fused multiply-adds.
double guard(const world::LocalMatterPlane& plane) {
    return 128 * std::numeric_limits<double>::epsilon() * (std::abs(plane.offsetMeters) + diagonalScale);
}

enum class Side { inside, outside, cut };

Side classify(const world::LocalMatterPlane& plane) {
    world::Vector3Double minimum, maximum;
    for (auto axis : world::coordinateAxes) {
        minimum.*axis = -width;
        maximum.*axis = (edge + 1) * width;
        if (plane.inward.*axis < 0) {
            std::swap(minimum.*axis, maximum.*axis);
        }
    }
    const auto margin = guard(plane);
    if (world::evaluateLocalPlane(plane, maximum) < -margin) {
        return Side::outside;
    }
    return world::evaluateLocalPlane(plane, minimum) > margin ? Side::inside : Side::cut;
}

using Offsets = std::array<int, 3>;
constexpr std::array indexAxes{&voxelGrid::VoxelIndex::coordinateX, &voxelGrid::VoxelIndex::coordinateY,
                               &voxelGrid::VoxelIndex::coordinateZ};

int lastOccupied(const SurfaceTile& tile, const world::LocalMatterVolume& volume, const world::LocalMatterPlane& plane,
                 Offsets offsets, bool reversed) {
    const auto axis = plane.dominantAxis;
    offsets[axis] = reversed ? edge - 1 : 0;
    const world::Vector3Double center{(offsets[0] + 0.5) * width, (offsets[1] + 0.5) * width,
                                      (offsets[2] + 0.5) * width};
    // Central symmetry gives majority occupancy precisely on the inside of a single plane.
    // Walking outward by one cell changes this normalized signed distance by exactly -width.
    const auto crossing = world::evaluateLocalPlane(plane, center) / width;
    if (crossing < -1 || crossing > edge + 1) {
        return crossing < 0 ? -1 : edge;
    }
    const auto nearest = static_cast<int>(std::round(crossing));
    if (nearest >= -1 && nearest <= edge && std::abs(crossing - nearest) * width <= guard(plane)) {
        // Use S09b's query-anchored volume and half-volume roundoff rule in the numerical tie band.
        offsets[axis] = reversed ? edge - 1 - nearest : nearest;
        auto index = tile.box.lower;
        for (std::size_t component = 0; component < 3; ++component) {
            index.*indexAxes[component] += offsets[component];
        }
        const auto box = voxelGrid::singleVoxelSpaceBox(index);
        const auto local = world::relativeBox(box, voxelGrid::voxelCornerMeters(tile.box.lower));
        const auto& extent = tile.source.matter->fields->extents[volume.point];
        const auto amount = world::intersectLocalMatter(volume, extent, box, local);
        constexpr auto cutoff = (0.5 - 32 * std::numeric_limits<double>::epsilon()) * width * width * width;
        return amount >= cutoff ? nearest : nearest - 1;
    }
    return static_cast<int>(std::floor(crossing));
}

std::uint8_t face(std::size_t axis, bool positive) {
    return static_cast<std::uint8_t>(1U << (axis * 2 + positive));
}

void appendCells(SurfaceTile& tile, SurfaceGeometry& projection, const world::LocalMatterVolume& volume,
                 const world::LocalMatterPlane& plane) {
    const auto axis = plane.dominantAxis;
    const auto first = (axis + 1) % 3;
    const auto second = (axis + 2) % 3;
    const bool reversed = plane.inward.*world::coordinateAxes[axis] > 0;
    std::array<std::array<int, edge + 2>, edge + 2> levels;
    Offsets offsets{};
    for (int row = 0; row <= edge + 1; ++row) {
        offsets[second] = row - 1;
        for (int column = 0; column <= edge + 1; ++column) {
            offsets[first] = column - 1;
            levels[row][column] = lastOccupied(tile, volume, plane, offsets, reversed);
        }
    }
    tile.singlePlane = true;
    for (int row = 1; row <= edge; ++row) {
        offsets[second] = row - 1;
        for (int column = 1; column <= edge; ++column) {
            offsets[first] = column - 1;
            const auto top = levels[row][column];
            for (int level = std::min(top, edge - 1); level >= 0; --level) {
                std::uint8_t mask = level == top ? face(axis, !reversed) : 0;
                if (level > levels[row][column - 1]) {
                    mask |= face(first, false);
                }
                if (level > levels[row][column + 1]) {
                    mask |= face(first, true);
                }
                if (level > levels[row - 1][column]) {
                    mask |= face(second, false);
                }
                if (level > levels[row + 1][column]) {
                    mask |= face(second, true);
                }
                if (!mask) {
                    break;
                }
                offsets[axis] = reversed ? edge - 1 - level : level;
                projection.cells.push_back(
                    {static_cast<std::uint8_t>(offsets[0]), static_cast<std::uint8_t>(offsets[1]),
                     static_cast<std::uint8_t>(offsets[2]), mask, 0, 1, surfaceVolumePointPlusOne(volume.point)});
            }
        }
    }
    if (!projection.cells.empty()) {
        projection.exposures.push_back({volume.point, 1});
    }
}
} // namespace

std::expected<bool, std::string> projectPlane(SurfaceTile& tile, SurfaceGeometry& projection,
                                              std::stop_token cancellation) {
    const auto halo = voxelGrid::voxelSpaceBox(voxelGrid::haloBox(tile.box));
    const auto& matter = *tile.source.matter;
    std::optional<world::LocalMatterVolume> owner;
    std::size_t cut = 0;
    for (const auto point : world::closedCandidates(matter, halo)) {
        if (cancellation.stop_requested()) {
            return std::unexpected("Surface projection cancelled");
        }
        const auto& extent = matter.fields->extents[point];
        const auto bounds = world::volumeBounds(extent);
        if (!world::boxesOverlap(bounds, halo, true)) {
            continue;
        }
        auto candidate = world::localMatterVolume(point, extent, bounds, voxelGrid::voxelCornerMeters(tile.box.lower));
        bool excluded = false;
        unsigned intersections = 0;
        std::size_t candidateCut = 0;
        for (std::size_t index = 0; index < candidate.localPlanes.size(); ++index) {
            const auto result = classify(candidate.localPlanes[index]);
            if (result == Side::outside) {
                excluded = true;
                break;
            }
            if (result == Side::cut) {
                ++intersections;
                candidateCut = index;
            }
        }
        if (excluded) {
            continue;
        }
        if (owner || intersections > 1) {
            return false;
        }
        if (!intersections) {
            return true;
        }
        owner = std::move(candidate);
        cut = candidateCut;
    }
    if (owner) {
        appendCells(tile, projection, *owner, owner->localPlanes[cut]);
    }
    return true;
}
} // namespace derivean::engine::terrainDetail
