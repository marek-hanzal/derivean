#pragma once
#include "material-geometry/schema/SectionInequality.hpp"
#include "matter-section/schema/SectionPatch.hpp"
#include <algorithm>
#include <cmath>
#include <span>

namespace derivean::world {
using SectionPolygon = std::vector<SectionCoordinate>;

inline double sectionValue(const SectionInequality& constraint, SectionCoordinate coordinate) {
    return constraint.offset + constraint.horizontal * coordinate.horizontal +
           constraint.vertical * coordinate.vertical;
}

inline SectionPolygon clipSectionPolygon(const SectionPolygon& polygon, const SectionInequality& constraint,
                                         bool inside = true) {
    if (polygon.empty()) {
        return {};
    }
    const auto evaluate = [&](SectionCoordinate coordinate) {
        const double value = sectionValue(constraint, coordinate);
        return inside ? value : -value;
    };
    SectionPolygon next;
    next.reserve(polygon.size() + 1);
    auto previous = polygon.back();
    double previousValue = evaluate(previous);
    for (const auto current : polygon) {
        const double value = evaluate(current);
        if ((previousValue < 0 && value > 0) || (previousValue > 0 && value < 0)) {
            const double fraction = previousValue / (previousValue - value);
            next.push_back({std::lerp(previous.horizontal, current.horizontal, fraction),
                            std::lerp(previous.vertical, current.vertical, fraction)});
        }
        if (value >= 0) {
            next.push_back(current);
        }
        previous = current;
        previousValue = value;
    }
    if (next.size() < 3) {
        return {};
    }
    return next;
}

inline SectionPolygon sectionFootprint(std::span<const SectionInequality> constraints) {
    SectionPolygon polygon{{0, 0}, {1, 0}, {1, 1}, {0, 1}};
    for (const auto& constraint : constraints) {
        if (constraint.horizontal == 0 && constraint.vertical == 0) {
            if (constraint.offset < 0 || (constraint.offset == 0 && constraint.changePerMeter < 0)) {
                return {};
            }
            continue;
        }
        polygon = clipSectionPolygon(polygon, constraint);
        if (polygon.empty()) {
            break;
        }
    }
    return polygon;
}

inline double sectionPolygonArea(const SectionPolygon& polygon) {
    double twiceArea = 0;
    for (std::size_t corner = 2; corner < polygon.size(); ++corner) {
        const auto first = polygon.front();
        const auto second = polygon[corner - 1];
        const auto third = polygon[corner];
        twiceArea += (second.horizontal - first.horizontal) * (third.vertical - first.vertical) -
                     (second.vertical - first.vertical) * (third.horizontal - first.horizontal);
    }
    return std::abs(twiceArea) * 0.5;
}

inline void appendSectionPatch(std::vector<SectionPatch>& patches, double area, std::uint32_t point,
                               SectionPolygon polygon) {
    const double occupiedArea = area * sectionPolygonArea(polygon);
    if (occupiedArea > 0) {
        patches.push_back({point, std::move(polygon), occupiedArea});
    }
}

// Each exterior piece belongs to the first inequality that excludes it.
// The remaining interior keeps its owner until the caller resolves contact.
inline void splitSectionPatch(std::vector<SectionPatch>& outside, std::vector<SectionPatch>& inside,
                              SectionPatch& patch, double area, std::span<const SectionInequality> edges) {
    for (const auto& edge : edges) {
        if (std::ranges::all_of(patch.polygon, [&](SectionCoordinate vertex) {
                return sectionValue(edge, vertex) <= 0;
            })) {
            outside.push_back(std::move(patch));
            return;
        }
    }
    auto remainder = std::move(patch.polygon);
    for (const auto& edge : edges) {
        auto interior = clipSectionPolygon(remainder, edge);
        if (interior.empty()) {
            appendSectionPatch(outside, area, patch.point, std::move(remainder));
            return;
        }
        appendSectionPatch(outside, area, patch.point, clipSectionPolygon(remainder, edge, false));
        remainder = std::move(interior);
    }
    appendSectionPatch(inside, area, patch.point, std::move(remainder));
}
} // namespace derivean::world
