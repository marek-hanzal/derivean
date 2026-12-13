#include "matter-section/fn/ReadSection.hpp"
#include "material-geometry/fn/Orientation.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include <algorithm>
#include <limits>

namespace derivean::world {
Vector3Double sectionPosition(const SectionPlane& plane, SectionCoordinate coordinate) {
    return addVectors(plane.originMeters, addVectors(scaleVector(plane.horizontalSpanMeters, coordinate.horizontal),
                                                     scaleVector(plane.verticalSpanMeters, coordinate.vertical)));
}

namespace {
using Polygon = std::vector<SectionCoordinate>;

SectionInequality sectionInequality(const BoundaryPlane& boundary, const SectionPlane& plane) {
    const auto horizontal = plane.horizontalSpanMeters;
    const auto vertical = plane.verticalSpanMeters;
    const auto offset = subtractVectors(plane.originMeters, boundary.cornersMeters.front());
    // A coordinate plane needs no multiplication by the triangle area. Preserve
    // adjacent heights even when the area itself loses digits to cancellation.
    const auto& corners = boundary.cornersMeters;
    for (auto axis : {&Vector3Double::coordinateX, &Vector3Double::coordinateY, &Vector3Double::coordinateZ}) {
        if (corners[0].*axis == corners[1].*axis && corners[0].*axis == corners[2].*axis) {
            const double direction = boundary.inward.*axis > 0 ? 1 : -1;
            return {direction * (offset.*axis), direction * (horizontal.*axis), direction * (vertical.*axis)};
        }
    }
    const SectionInequality result{computeDotProduct(boundary.inward, offset),
                                   computeDotProduct(boundary.inward, horizontal),
                                   computeDotProduct(boundary.inward, vertical)};
    // Compare against the six products before cancellation. Recompute the
    // whole inequality if the span projections lose five or more bits.
    const auto scale = [&](Vector3Double vector) {
        return computeDotProduct(
            boundary.absoluteProductSums,
            {std::abs(vector.coordinateX), std::abs(vector.coordinateY), std::abs(vector.coordinateZ)});
    };
    const double magnitude = std::max(scale(horizontal), scale(vertical));
    const double largest = std::max(std::abs(result.horizontal), std::abs(result.vertical));
    if (largest > magnitude / 32 && std::max(largest, std::abs(result.offset)) > scale(offset) / 32) {
        return result;
    }
    // A distant parallel plane can decide the entire rectangle without exact
    // arithmetic. Include every vertex contributing to the projected scale.
    const double separation = std::abs(result.offset) - std::abs(result.horizontal) - std::abs(result.vertical);
    if (separation > 0) {
        const double reference =
            scale(plane.originMeters) + scale(corners[0]) + scale(corners[1]) + scale(corners[2]) + 2 * magnitude;
        if (separation > 64 * std::numeric_limits<double>::epsilon() * reference) {
            return result;
        }
    }
    return preciseSectionInequality(boundary, plane.originMeters, horizontal, vertical);
}

SpaceBox sectionBounds(const MaterialVolume& rectangle, SpaceBox coverage) {
    auto bounds = volumeBounds(rectangle);
    double scaleMeters = 0;
    for (const auto& corner : {bounds.lowerMeters, bounds.upperMeters, coverage.lowerMeters, coverage.upperMeters}) {
        scaleMeters = std::max(
            {scaleMeters, std::abs(corner.coordinateX), std::abs(corner.coordinateY), std::abs(corner.coordinateZ)});
    }
    // Include both owners across a cell wall even when the rounded rectangle
    // lies entirely on one side. The bound is derived in docs/matter.md.
    const double marginMeters = 128 * std::numeric_limits<double>::epsilon() * scaleMeters;
    const Vector3Double margin{marginMeters, marginMeters, marginMeters};
    return {subtractVectors(bounds.lowerMeters, margin), addVectors(bounds.upperMeters, margin)};
}

bool sharedTriangle(const MatterSnapshot& snapshot, std::uint32_t point, const BoundaryPlane& boundary) {
    // The opposite owner must contain all three original vertices. A nearby
    // independent surface can bound a real gap, even at the last binary digit.
    const auto& corners = boundary.cornersMeters;
    for (auto other : candidates(snapshot, {corners.front(), corners.front()})) {
        const auto& positions = snapshot.fields->extents[other].cornersMeters;
        if (other != point && std::ranges::all_of(corners, [&](Vector3Double corner) {
                return std::ranges::find(positions, corner) != positions.end();
            })) {
            return true;
        }
    }
    return false;
}

Polygon intersectPlane(const SectionPlane& plane, Vector3Double normal, const MatterSnapshot& snapshot,
                       std::uint32_t point) {
    const auto& volume = snapshot.fields->extents[point];
    // Clip the query rectangle against each tetrahedral face in dimensionless section coordinates.
    Polygon polygon{{0, 0}, {1, 0}, {1, 1}, {0, 1}};
    Polygon next;
    for (const auto& boundary : volumePlanes(volume)) {
        const auto [offset, horizontal, vertical, withinBand] = sectionInequality(boundary, plane);
        const bool exactContact = horizontal == 0 && vertical == 0 && offset == 0;
        if (exactContact || (withinBand && sharedTriangle(snapshot, point, boundary))) {
            const bool inwardPositive = computeDotProduct(boundary.inward, normal) > 0;
            if (plane.positiveNormalSide != inwardPositive) {
                return {};
            }
            continue;
        }
        const auto evaluate = [&](SectionCoordinate coordinate) {
            return offset + horizontal * coordinate.horizontal + vertical * coordinate.vertical;
        };
        next.clear();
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
        next.swap(polygon);
    }
    return polygon;
}

double polygonArea(const Polygon& polygon) {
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
} // namespace

std::expected<SectionReading, std::string> readSection(const MatterView& view, SectionPlane plane) {
    const auto normal = orientedAreaVector(plane.horizontalSpanMeters, plane.verticalSpanMeters);
    const double area = computeVectorLength(normal);
    if (!view || !std::isfinite(area) || !(area > 0)) {
        return std::unexpected("section requires a committed state and two independent spans");
    }
    const MaterialVolume rectangle{{plane.originMeters, sectionPosition(plane, {1, 0}), sectionPosition(plane, {1, 1}),
                                    sectionPosition(plane, {0, 1})}};
    for (const auto& position : rectangle.cornersMeters) {
        if (!finitePosition(position)) {
            return std::unexpected("non-finite section corner");
        }
    }
    SectionReading reading{view->fields, plane, {}};
    for (const auto point : candidates(*view, sectionBounds(rectangle, view->layout.coverage))) {
        auto polygon = intersectPlane(plane, normal, *view, point);
        const double occupiedArea = area * polygonArea(polygon);
        if (occupiedArea > 0) {
            reading.patches.push_back({point, std::move(polygon), occupiedArea});
        }
    }
    return reading;
}
} // namespace derivean::world
