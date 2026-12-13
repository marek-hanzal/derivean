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

SectionInequality sectionInequality(const BoundaryPlane& boundary, const SectionPlane& plane, Vector3Double movement) {
    const auto horizontal = plane.horizontalSpanMeters;
    const auto vertical = plane.verticalSpanMeters;
    const auto offset = subtractVectors(plane.originMeters, boundary.cornersMeters.front());
    // A coordinate plane needs no multiplication by the triangle area. Preserve
    // adjacent heights even when the area itself loses digits to cancellation.
    const auto& corners = boundary.cornersMeters;
    for (auto axis : {&Vector3Double::coordinateX, &Vector3Double::coordinateY, &Vector3Double::coordinateZ}) {
        if (corners[0].*axis == corners[1].*axis && corners[0].*axis == corners[2].*axis) {
            const double direction = boundary.inward.*axis > 0 ? 1 : -1;
            return {direction * (offset.*axis), direction * (horizontal.*axis), direction * (vertical.*axis),
                    direction * (movement.*axis)};
        }
    }
    const SectionInequality result{
        computeDotProduct(boundary.inward, offset), computeDotProduct(boundary.inward, horizontal),
        computeDotProduct(boundary.inward, vertical), computeDotProduct(boundary.inward, movement)};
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
    return preciseSectionInequality(boundary, plane.originMeters, horizontal, vertical, movement);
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

using Constraints = std::array<SectionInequality, 4>;

double contactDistance(const BoundaryPlane& boundary, const SectionInequality& inequality, Vector3Double movement) {
    // Only the owner on the requested side can require a positive displacement.
    // The extrema of a linear function on the rectangle occur at its corners.
    if (!inequality.withinContactBand || inequality.changePerMeter <= 0) {
        return 0;
    }
    const double minimum =
        inequality.offset + std::min(0.0, inequality.horizontal) + std::min(0.0, inequality.vertical);
    if (minimum >= 0) {
        return 0;
    }
    const double distance = -minimum / inequality.changePerMeter;
    // Large planetary coordinates do not justify merging nearby sheets. Limit
    // input rounding to half a spacing and the local arithmetic of the triangle.
    double spacing = 0;
    double extent = 0;
    for (const auto& corner : boundary.cornersMeters) {
        const double coordinate = std::abs(computeDotProduct(corner, movement));
        spacing = std::max(spacing, std::nextafter(coordinate, std::numeric_limits<double>::infinity()) - coordinate);
        const auto difference = subtractVectors(corner, boundary.cornersMeters.front());
        extent = std::max({extent, std::abs(difference.coordinateX), std::abs(difference.coordinateY),
                           std::abs(difference.coordinateZ)});
    }
    const double limit = 0.5 * spacing + 4 * std::numeric_limits<double>::epsilon() * extent;
    return distance <= limit ? distance : 0;
}

Vector3Double sectionDirection(Vector3Double normal, bool positive) {
    auto axis = &Vector3Double::coordinateX;
    for (auto component : {&Vector3Double::coordinateY, &Vector3Double::coordinateZ}) {
        if (std::abs(normal.*component) > std::abs(normal.*axis)) {
            axis = component;
        }
    }
    Vector3Double movement{};
    movement.*axis = ((normal.*axis > 0) == positive) ? 1 : -1;
    return movement;
}

Polygon intersectPlane(const Constraints& constraints, double displacement) {
    // Clip the query rectangle against each tetrahedral face in dimensionless section coordinates.
    Polygon polygon{{0, 0}, {1, 0}, {1, 1}, {0, 1}};
    Polygon next;
    for (const auto& constraint : constraints) {
        const double horizontal = constraint.horizontal;
        const double vertical = constraint.vertical;
        const double offset = std::fma(displacement, constraint.changePerMeter, constraint.offset);
        if (horizontal == 0 && vertical == 0) {
            if (offset < 0 || (offset == 0 && constraint.changePerMeter < 0)) {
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
    const auto movement = sectionDirection(normal, plane.positiveNormalSide);
    const auto bounds = sectionBounds(rectangle, view->layout.coverage);
    const auto points = candidates(*view, bounds);
    std::vector<Constraints> constraints(points.size());
    double displacement = 0;
    for (std::size_t index = 0; index < points.size(); ++index) {
        const auto point = points[index];
        const auto planes = volumePlanes(view->fields->extents[point]);
        for (std::size_t face = 0; face < planes.size(); ++face) {
            constraints[index][face] = sectionInequality(planes[face], plane, movement);
        }
        for (std::size_t face = 0; face < planes.size(); ++face) {
            const auto& boundary = planes[face];
            const double required = contactDistance(boundary, constraints[index][face], movement);
            if (required <= displacement) {
                continue;
            }
            // Only a surface covering part of this rectangle can select its side.
            // A neighbouring cell or a contact confined to a line has no area.
            auto footprint = constraints[index];
            footprint[face] = {1, 0, 0, 0};
            if (polygonArea(intersectPlane(footprint, required)) > 0 && sharedTriangle(*view, point, boundary)) {
                displacement = required;
            }
        }
    }
    // Move the entire section once. Every tetrahedron, even one touching the
    // interface only along an edge, must be clipped in the same plane.
    displacement *= 1 + 8 * std::numeric_limits<double>::epsilon();
    SectionReading reading{view->fields, plane, {}};
    for (std::size_t index = 0; index < points.size(); ++index) {
        const auto point = points[index];
        auto polygon = intersectPlane(constraints[index], displacement);
        const double occupiedArea = area * polygonArea(polygon);
        if (occupiedArea > 0) {
            reading.patches.push_back({point, std::move(polygon), occupiedArea});
        }
    }
    return reading;
}
} // namespace derivean::world
