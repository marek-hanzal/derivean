#include "matter-section/fn/ReadSection.hpp"
#include "material-geometry/fn/Orientation.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-section/fn/SectionClipping.hpp"
#include "matter-section/schema/SectionContact.hpp"
#include <algorithm>
#include <limits>

namespace derivean::world {
Vector3Double sectionPosition(const SectionPlane& plane, SectionCoordinate coordinate) {
    return addVectors(plane.originMeters, addVectors(scaleVector(plane.horizontalSpanMeters, coordinate.horizontal),
                                                     scaleVector(plane.verticalSpanMeters, coordinate.vertical)));
}

namespace {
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
    const double normalLength = computeVectorLength(boundary.inward);
    const double slopeScale = normalLength * std::max(computeVectorLength(horizontal), computeVectorLength(vertical));
    const double angularMargin = 32 * std::numeric_limits<double>::epsilon() * slopeScale;
    if (largest > std::max(magnitude / 32, angularMargin) &&
        std::max(largest, std::abs(result.offset)) > scale(offset) / 32) {
        return result;
    }
    // A distant parallel plane can decide the entire rectangle without exact
    // arithmetic. Include every vertex contributing to the projected scale.
    const double separation = std::abs(result.offset) - std::abs(result.horizontal) - std::abs(result.vertical);
    if (separation > 0) {
        // The exact contact test uses the full triangle's edge scale. Even a
        // small tile must cover that term before it can rule out contact.
        const double edgeScale = normalLength * std::max(computeVectorLength(subtractVectors(corners[1], corners[0])),
                                                         computeVectorLength(subtractVectors(corners[2], corners[0])));
        const double reference = scale(plane.originMeters) + scale(corners[0]) + scale(corners[1]) + scale(corners[2]) +
                                 2 * magnitude + slopeScale + edgeScale;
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

SectionContact projectContact(const Constraints& constraints, std::uint32_t point, std::size_t face) {
    // At each section coordinate the displacement to the shared plane is
    // -faceValue / changePerMeter. Substitute it into the other three face
    // inequalities to obtain this triangle's footprint in section coordinates.
    const auto& surface = constraints[face];
    SectionContact contact{point, {}};
    for (std::size_t index = 0; index < contact.edges.size(); ++index) {
        const auto& other = constraints[(face + index + 1) % constraints.size()];
        const auto coefficient = [&](double value, double correction) {
            return std::fma(-correction / surface.changePerMeter, other.changePerMeter, value);
        };
        contact.edges[index] = {coefficient(other.offset, surface.offset),
                                coefficient(other.horizontal, surface.horizontal),
                                coefficient(other.vertical, surface.vertical), 0};
    }
    return contact;
}

void applyContact(SectionReading& reading, const SectionContact& contact, double area) {
    auto polygon = sectionFootprint(contact.edges);
    if (sectionPolygonArea(polygon) == 0) {
        return;
    }
    std::vector<SectionPatch> retained;
    retained.reserve(reading.patches.size() + 1);
    for (auto& patch : reading.patches) {
        subtractSectionContact(retained, patch, area, contact.edges);
    }
    appendSectionPatch(retained, area, contact.point, std::move(polygon));
    reading.patches.swap(retained);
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
    SectionReading reading{view->fields, plane, {}};
    std::vector<SectionContact> contacts;
    for (const auto point : candidates(*view, bounds)) {
        const auto planes = volumePlanes(view->fields->extents[point]);
        Constraints constraints{};
        for (std::size_t face = 0; face < planes.size(); ++face) {
            constraints[face] = sectionInequality(planes[face], plane, movement);
        }
        appendSectionPatch(reading.patches, area, point, sectionFootprint(constraints));
        for (std::size_t face = 0; face < planes.size(); ++face) {
            const auto& surface = constraints[face];
            if (surface.withinContactBand && surface.changePerMeter > 0 &&
                (surface.offset != 0 || surface.horizontal != 0 || surface.vertical != 0) &&
                sharedTriangle(*view, point, planes[face])) {
                contacts.push_back(projectContact(constraints, point, face));
            }
        }
    }
    for (const auto& contact : contacts) {
        applyContact(reading, contact, area);
    }
    return reading;
}
} // namespace derivean::world
