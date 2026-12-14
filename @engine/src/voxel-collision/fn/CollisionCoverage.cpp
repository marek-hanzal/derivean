#include "voxel-collision/fn/CollisionCoverage.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <optional>
#include <vector>

namespace derivean::engine::voxelCollision {
namespace {

using Coordinates = std::array<double, 3>;

[[nodiscard]] Coordinates components(world::Vector3Double vector) {
    return {vector.coordinateX, vector.coordinateY, vector.coordinateZ};
}

struct Bounds {
    Coordinates lower;
    Coordinates upper;
};

struct SegmentInterval {
    double lower = 0.0;
    double upper = 1.0;
    bool includesLower = true;
    bool includesUpper = true;
};

[[nodiscard]] std::optional<SegmentInterval> intersectionWithRay(const world::SpaceBox& box, const Coordinates& start,
                                                                 const Coordinates& direction) {
    SegmentInterval interval;
    const auto minimum = components(box.lowerMeters);
    const auto maximum = components(box.upperMeters);
    for (std::size_t axis = 0; axis < start.size(); ++axis) {
        if (direction[axis] == 0.0) {
            if (start[axis] < minimum[axis] || start[axis] >= maximum[axis]) {
                return std::nullopt;
            }
            continue;
        }
        const double lowerSide = (minimum[axis] - start[axis]) / direction[axis];
        const double upperSide = (maximum[axis] - start[axis]) / direction[axis];
        const auto [lower, upper] = std::minmax(lowerSide, upperSide);
        if (lower >= interval.lower) {
            interval.includesLower = direction[axis] > 0.0 && (lower > interval.lower || interval.includesLower);
            interval.lower = lower;
        }
        if (upper <= interval.upper) {
            interval.includesUpper = direction[axis] < 0.0 && (upper < interval.upper || interval.includesUpper);
            interval.upper = upper;
        }
    }
    if (interval.lower > interval.upper ||
        (interval.lower == interval.upper && !(interval.includesLower && interval.includesUpper))) {
        return std::nullopt;
    }
    return interval;
}

// Peel up to six disjoint boxes off the overlap, leaving only space the region does not own.
void appendUncovered(std::vector<Bounds>& uncovered, Bounds remaining, const Bounds& region) {
    for (std::size_t axis = 0; axis < remaining.lower.size(); ++axis) {
        if (remaining.lower[axis] >= region.upper[axis] || remaining.upper[axis] <= region.lower[axis]) {
            uncovered.push_back(remaining);
            return;
        }
    }
    for (std::size_t axis = 0; axis < remaining.lower.size(); ++axis) {
        if (remaining.lower[axis] < region.lower[axis]) {
            auto outside = remaining;
            outside.upper[axis] = region.lower[axis];
            uncovered.push_back(outside);
            remaining.lower[axis] = region.lower[axis];
        }
        if (remaining.upper[axis] > region.upper[axis]) {
            auto outside = remaining;
            outside.lower[axis] = region.upper[axis];
            uncovered.push_back(outside);
            remaining.upper[axis] = region.upper[axis];
        }
    }
}

} // namespace

bool coversRay(std::span<const world::SpaceBox> boxes, world::Vector3Double start, world::Vector3Double direction) {
    const auto startCoordinates = components(start);
    const auto directionCoordinates = components(direction);
    std::vector<SegmentInterval> covered;
    covered.reserve(boxes.size());
    for (const auto& box : boxes) {
        if (auto interval = intersectionWithRay(box, startCoordinates, directionCoordinates)) {
            covered.push_back(*interval);
        }
    }
    std::ranges::sort(covered, [](const SegmentInterval& left, const SegmentInterval& right) {
        return left.lower < right.lower || (left.lower == right.lower && left.includesLower && !right.includesLower);
    });
    double includedUntil = 0.0;
    bool includesEnd = false;
    for (const auto interval : covered) {
        if (interval.lower > includedUntil ||
            (interval.lower == includedUntil && !(includesEnd || interval.includesLower))) {
            return false;
        }
        if (interval.upper >= includedUntil) {
            includesEnd = interval.includesUpper || (interval.upper == includedUntil && includesEnd);
            includedUntil = interval.upper;
        }
    }
    return includedUntil == 1.0 && includesEnd;
}

bool coversSupportSweep(std::span<const world::SpaceBox> boxes, world::Vector3Double start, world::Vector3Double end,
                        double radius) {
    const auto startCoordinates = components(start);
    const auto endCoordinates = components(end);
    Bounds envelope;
    for (std::size_t axis = 0; axis < envelope.lower.size(); ++axis) {
        envelope.lower[axis] = std::min(startCoordinates[axis], endCoordinates[axis]) - radius;
        const double upper = std::max(startCoordinates[axis], endCoordinates[axis]) + radius;
        envelope.upper[axis] = std::nextafter(upper, std::numeric_limits<double>::infinity());
    }
    std::vector<Bounds> uncovered{envelope};
    std::vector<Bounds> nextUncovered;
    for (const auto& box : boxes) {
        const Bounds region{components(box.lowerMeters), components(box.upperMeters)};
        for (const auto& fragment : uncovered) {
            appendUncovered(nextUncovered, fragment, region);
        }
        if (nextUncovered.empty()) {
            return true;
        }
        uncovered.swap(nextUncovered);
        nextUncovered.clear();
    }
    return false;
}

} // namespace derivean::engine::voxelCollision
