#include "voxel-grid/fn/ConnectedVolumePoints.hpp"
#include "local-matter/schema/LocalMatterRegion.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "matter-exposure/fn/SubtractCoveredFace.hpp"
#include "terrain-detail/constant/CoverageBudget.hpp"
#include "voxel-grid/fn/VoxelBoxLayout.hpp"
#include "voxel-grid/fn/VoxelGrid.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace derivean::engine::voxelGrid {
namespace {
using Points = std::span<const std::uint16_t>;
static_assert(terrainDetail::maximumSourcePoints <= std::numeric_limits<std::uint16_t>::max());

std::size_t component(std::span<std::uint16_t> parents, std::size_t index) {
    while (parents[index] != index) {
        parents[index] = parents[parents[index]];
        index = parents[index];
    }
    return index;
}

bool connected(const world::LocalMatterRegion& region, world::SpaceBox cell, VolumeContactScratch& scratch) {
    const auto& points = scratch.points;
    auto& parents = scratch.parents;
    parents.resize(points.size());
    std::iota(parents.begin(), parents.end(), std::uint16_t{0});
    std::size_t components = points.size();
    for (const auto& contact : region.boundary.contacts) {
        if (!world::boxesOverlap(contact.bounds, cell, true)) {
            continue;
        }
        const auto& first = region.volumes[contact.firstVolume];
        const auto& second = region.volumes[contact.secondVolume];
        const auto left = std::ranges::lower_bound(points, first.point);
        const auto right = std::ranges::lower_bound(points, second.point);
        if (left == points.end() || *left != first.point || right == points.end() || *right != second.point) {
            continue;
        }
        const auto firstRoot = component(parents, static_cast<std::size_t>(left - points.begin()));
        const auto secondRoot = component(parents, static_cast<std::size_t>(right - points.begin()));
        // Two tetrahedra can occupy this voxel and meet only elsewhere. Clip the common face
        // itself, not just its bounding box. Shared edges and corners have no contact area.
        if (firstRoot != secondRoot &&
            world::hasSharedFaceArea(first.boundaries[contact.firstBoundary], second.boundaries[contact.secondBoundary],
                                     first.localPlanes[contact.firstBoundary].dominantAxis, cell)) {
            parents[firstRoot] = static_cast<std::uint16_t>(secondRoot);
            if (--components == 1) {
                return true;
            }
        }
    }
    return false;
}
} // namespace

std::expected<Points, std::string> connectedVolumePoints(const Geometry& geometry, const Voxel& voxel,
                                                         VolumeContactScratch& scratch) try {
    if (!geometry.matter || !geometry.matter->fields || !containsVoxel(geometry.box, voxel.index) ||
        voxel.volumeContributionOffset > geometry.volumeContributions.size() ||
        voxel.volumeContributionCount > geometry.volumeContributions.size() - voxel.volumeContributionOffset) {
        return std::unexpected("Invalid volume ownership geometry");
    }
    const auto count = geometry.matter->fields->extents.size();
    if (count > terrainDetail::maximumSourcePoints) {
        return std::unexpected("Volume ownership exceeds the terrain source budget");
    }
    bool found = false;
    scratch.points.clear();
    for (const auto& part : volumeContributions(geometry, voxel)) {
        if (part.point >= count || !std::isfinite(part.occupiedCubicMeters) || part.occupiedCubicMeters < 0) {
            return std::unexpected("Invalid physical volume contribution");
        }
        if (part.occupiedCubicMeters == 0) {
            continue;
        }
        if (!found) {
            scratch.singlePoint = static_cast<std::uint16_t>(part.point);
            found = true;
        } else {
            if (scratch.points.empty()) {
                scratch.points.push_back(scratch.singlePoint);
            }
            scratch.points.push_back(static_cast<std::uint16_t>(part.point));
        }
    }
    if (scratch.points.empty()) {
        return found ? Points{&scratch.singlePoint, 1} : Points{};
    }
    std::ranges::sort(scratch.points);
    if (std::ranges::adjacent_find(scratch.points) != scratch.points.end()) {
        return std::unexpected("Repeated physical volume in voxel");
    }
    if (!scratch.region || scratch.region->view != geometry.matter || scratch.box != geometry.box) {
        auto prepared = world::prepareLocalMatter(geometry.matter, voxelSpaceBox(geometry.box));
        if (!prepared) {
            return std::unexpected(prepared.error());
        }
        scratch.region = std::move(*prepared);
        scratch.box = geometry.box;
    }
    return connected(*scratch.region, singleVoxelSpaceBox(voxel.index), scratch) ? Points{scratch.points} : Points{};
} catch (const std::bad_alloc&) {
    return std::unexpected("Volume contact allocation failed");
} catch (const std::length_error&) {
    return std::unexpected("Volume contact capacity exceeded");
}
} // namespace derivean::engine::voxelGrid
