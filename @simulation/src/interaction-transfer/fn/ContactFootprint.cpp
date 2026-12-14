#include "interaction-transfer/fn/ContactFootprint.hpp"
#include "interaction-transfer/schema/ExactContactBounds.hpp"
#include "material-geometry/schema/ExactPosition.hpp"
#include "matter-contact/fn/ContactPolygon.hpp"
#include "matter-section/fn/ClipExactPolygon.hpp"
#include <algorithm>
#include <cstddef>
#include <span>
#include <utility>
#include <vector>

namespace derivean::simulation::transfer::detail {
ExactContactBounds exactContactBounds(std::span<const world::ExactPosition> polygon) {
    ExactContactBounds bounds{polygon.front(), polygon.front()};
    for (const auto& corner : polygon.subspan(1)) {
        for (std::size_t axis = 0; axis < corner.size(); ++axis) {
            bounds.lowerMeters[axis] = std::min(bounds.lowerMeters[axis], corner[axis]);
            bounds.upperMeters[axis] = std::max(bounds.upperMeters[axis], corner[axis]);
        }
    }
    return bounds;
}

namespace {
bool boundsMayMeetInArea(const ExactContactBounds& first, const ExactContactBounds& second) {
    unsigned dimensions = 0;
    for (std::size_t axis = 0; axis < first.lowerMeters.size(); ++axis) {
        const auto& lower = std::max(first.lowerMeters[axis], second.lowerMeters[axis]);
        const auto& upper = std::min(first.upperMeters[axis], second.upperMeters[axis]);
        if (lower > upper) {
            return false;
        }
        dimensions += lower < upper;
    }
    return dimensions >= 2;
}

auto distanceInsidePlane(const world::FaceRational& boundary, std::size_t axis, bool lower) {
    return [&boundary, axis, lower](const world::ExactPosition& vertex) -> world::FaceRational {
        return lower ? vertex[axis] - boundary : boundary - vertex[axis];
    };
}
} // namespace

bool contactFootprintsOverlap(const world::ContactPolygon& polygon, const ExactContactBounds& bounds,
                              const ExactContactBounds& otherBounds) {
    if (!boundsMayMeetInArea(bounds, otherBounds)) {
        return false;
    }
    if (bounds == otherBounds) {
        return true;
    }
    auto common = polygon;
    for (std::size_t axis = 0; axis < otherBounds.lowerMeters.size(); ++axis) {
        common = world::clipExactPolygon(common, distanceInsidePlane(otherBounds.lowerMeters[axis], axis, true));
        common = world::clipExactPolygon(common, distanceInsidePlane(otherBounds.upperMeters[axis], axis, false));
    }
    return world::twiceContactAreaVector(common) != world::ExactPosition{};
}

void subtractContactFootprint(world::ContactPolygon polygon, const ExactContactBounds& cover,
                              std::vector<world::ContactPolygon>& uncovered) {
    if (!contactFootprintsOverlap(polygon, exactContactBounds(polygon), cover)) {
        uncovered.push_back(std::move(polygon));
        return;
    }
    for (std::size_t axis = 0; axis < cover.lowerMeters.size(); ++axis) {
        for (const bool lower : {true, false}) {
            const auto& boundary = lower ? cover.lowerMeters[axis] : cover.upperMeters[axis];
            const auto distance = distanceInsidePlane(boundary, axis, lower);
            // A clipping plane containing the face has no exterior of positive area.
            if (std::ranges::none_of(polygon, [&](const auto& vertex) {
                    return distance(vertex) < 0;
                })) {
                continue;
            }
            auto outside = world::clipExactPolygon(polygon, distance, false);
            if (world::twiceContactAreaVector(outside) != world::ExactPosition{}) {
                uncovered.push_back(std::move(outside));
            }
            polygon = world::clipExactPolygon(polygon, distance);
        }
    }
}
} // namespace derivean::simulation::transfer::detail
