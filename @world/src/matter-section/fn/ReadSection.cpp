#include "matter-section/fn/ReadSection.hpp"
#include "material-geometry/fn/Orientation.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "matter-section/fn/ReadExactSection.hpp"
#include "matter-section/fn/ResolveContacts.hpp"
#include "matter-section/fn/SectionClipping.hpp"
#include "matter-section/fn/SectionPassages.hpp"
#include <algorithm>
#include <limits>

namespace derivean::world {
Vector3Double sectionPosition(const SectionPlane& plane, SectionCoordinate coordinate) {
    return addVectors(plane.originMeters, addVectors(scaleVector(plane.horizontalSpanMeters, coordinate.horizontal),
                                                     scaleVector(plane.verticalSpanMeters, coordinate.vertical)));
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

namespace {
SectionInequality sectionInequality(const BoundaryPlane& boundary, const SectionPlane& plane, Vector3Double movement,
                                    double marginMeters) {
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
        // A connected plane can extend far beyond this triangle. The
        // spatial search margin bounds contact over the full inventory.
        const double reference = scale(plane.originMeters) + scale(corners[0]) + scale(corners[1]) + scale(corners[2]) +
                                 2 * magnitude + slopeScale;
        if (separation > normalLength * marginMeters + 64 * std::numeric_limits<double>::epsilon() * reference) {
            return result;
        }
    }
    return preciseSectionInequality(boundary, plane.originMeters, horizontal, vertical, movement);
}

double sectionMargin(SpaceBox bounds, SpaceBox coverage) {
    double scaleMeters = 0;
    for (const auto& corner : {bounds.lowerMeters, bounds.upperMeters, coverage.lowerMeters, coverage.upperMeters}) {
        scaleMeters = std::max(
            {scaleMeters, std::abs(corner.coordinateX), std::abs(corner.coordinateY), std::abs(corner.coordinateZ)});
    }
    // Include both owners across a cell wall even when the rounded rectangle
    // lies entirely on one side. The bound is derived in docs/matter.md.
    return 128 * std::numeric_limits<double>::epsilon() * scaleMeters;
}

using Constraints = std::array<SectionInequality, 4>;

SectionContact projectContact(const Constraints& constraints, std::uint32_t point, std::size_t face,
                              const BoundaryPlane& boundary) {
    // At each section coordinate the displacement to the shared plane is
    // -faceValue / changePerMeter. Substitute it into the other three face
    // inequalities to obtain this triangle's footprint in section coordinates.
    const auto& surface = constraints[face];
    const bool coincident = surface.offset == 0 && surface.horizontal == 0 && surface.vertical == 0;
    SectionContact contact{point, boundary.cornersMeters, surface.changePerMeter > 0, coincident, {}};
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

} // namespace

std::expected<SectionReading, std::string> readSection(const MatterView& view, SectionPlane plane) {
    if (view && view->fields && hasMaterialFieldGradients(*view->fields)) {
        return readExactSection(view, plane);
    }
    const auto normal = orientedAreaVector(plane.horizontalSpanMeters, plane.verticalSpanMeters);
    const double area = computeVectorLength(normal);
    if (!view || !view->fields || !std::isfinite(area) || !(area > 0)) {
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
    const auto bounds = volumeBounds(rectangle);
    const double marginMeters = sectionMargin(bounds, view->layout.coverage);
    const Vector3Double margin{marginMeters, marginMeters, marginMeters};
    const SpaceBox search{subtractVectors(bounds.lowerMeters, margin), addVectors(bounds.upperMeters, margin)};
    SectionReading reading{view->fields, plane, {}};
    std::vector<SectionContact> contacts;
    for (const auto point : candidates(*view, search)) {
        const auto planes = volumePlanes(view->fields->extents[point]);
        Constraints constraints{};
        for (std::size_t face = 0; face < planes.size(); ++face) {
            constraints[face] = sectionInequality(planes[face], plane, movement, marginMeters);
        }
        appendSectionPatch(reading.patches, area, point, sectionFootprint(constraints));
        for (std::size_t face = 0; face < planes.size(); ++face) {
            const auto& surface = constraints[face];
            if (surface.parallelCandidate && surface.changePerMeter != 0) {
                auto projected = projectContact(constraints, point, face, planes[face]);
                const auto footprint = sectionFootprint(projected.edges);
                if (sectionPolygonArea(footprint) > 0) {
                    for (auto vertex : footprint) {
                        projected.lower.horizontal = std::min(projected.lower.horizontal, vertex.horizontal);
                        projected.lower.vertical = std::min(projected.lower.vertical, vertex.vertical);
                        projected.upper.horizontal = std::max(projected.upper.horizontal, vertex.horizontal);
                        projected.upper.vertical = std::max(projected.upper.vertical, vertex.vertical);
                    }
                    contacts.push_back(projected);
                }
            }
        }
    }
    resolveContacts(reading, area, contacts, *view);
    return reading;
}
} // namespace derivean::world
