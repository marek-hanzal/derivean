#include "world-face/fn/FaceParts.hpp"

#include "world-face/fn/Connectivity.hpp"
#include "world-face/fn/FaceMetric.hpp"

namespace derivean::world {
namespace {

void appendOverlaps(std::vector<FacePart>& result, const WorldGrid& grid, const VolumePartition& partition,
                    const VolumeAddress& source, unsigned side, const VolumeAddress& target, FaceRegion face) {
    const auto bounds = volumeBounds(target);
    for (unsigned axis = 0; axis < 3; ++axis) {
        auto& lower = face.bounds.lower[axis];
        auto& upper = face.bounds.upper[axis];
        if (axis == face.side / 2) {
            const bool before = face.side % 2;
            if (before ? (lower <= bounds.lower[axis] || lower > bounds.upper[axis])
                       : (lower < bounds.lower[axis] || lower >= bounds.upper[axis])) {
                return;
            }
        } else {
            lower = std::max(lower, bounds.lower[axis]);
            upper = std::min(upper, bounds.upper[axis]);
            if (lower >= upper) {
                return;
            }
        }
    }
    const auto found = partition.find(target);
    if (found != partition.end()) {
        const unsigned count = found->second == Division::Horizontal ? 4 : 2;
        for (unsigned child = 0; child < count; ++child) {
            appendOverlaps(result, grid, partition, source, side, childVolume(target, found->second, child), face);
        }
        return;
    }
    // Both endpoints integrate the same rectangle in the lesser address's frame.
    const bool reverse = target < source;
    const auto canonical = reverse ? face : *acrossFace(grid, face);
    auto& part = result.emplace_back(FacePart{side, target, face.side, 0., {}});
    measureFace(part, grid, canonical.block, canonical.side, canonical.bounds, reverse);
}

} // namespace

std::vector<FacePart> faceParts(const WorldGrid& grid, const VolumePartition& partition, const VolumeAddress& address) {
    if (!validAddress(grid, address) || !isLeaf(partition, address)) {
        return {};
    }
    std::vector<FacePart> result;
    result.reserve(6);
    for (unsigned side = 0; side < 6; ++side) {
        const auto source = faceRegion(address, side);
        const auto target = acrossFace(grid, source);
        if (target) {
            appendOverlaps(result, grid, partition, address, side, touchingRoot(*target), *target);
        } else {
            auto& boundary = result.emplace_back();
            boundary.side = side;
            measureFace(boundary, grid, source.block, side, source.bounds, false);
        }
    }
    return result;
}

std::array<std::uint32_t, 4> surfaceNeighbors(const WorldGrid& grid, std::uint32_t surfaceCellIndex) noexcept {
    std::array<std::uint32_t, 4> result{};
    if (surfaceCellIndex >= grid.totalCellCount) {
        result.fill(grid.totalCellCount);
        return result;
    }
    const auto width = grid.panelWidth;
    const auto row = surfaceCellIndex / width;
    const VolumeAddress source{row / width, {surfaceCellIndex % width, row % width, grid.transitionIntervals}};
    for (unsigned side = 0; side < 4; ++side) {
        const auto target = touchingRoot(*acrossFace(grid, faceRegion(source, side)));
        result[side] = surfaceIndex(width, target.block, target.root[0], target.root[1]);
    }
    return result;
}

} // namespace derivean::world
