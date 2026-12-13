#include "matter-section/fn/ReadSection.hpp"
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
constexpr double relativeUncertainty = 16 * std::numeric_limits<double>::epsilon();

// Use the six original triple products. A normal component formed from two
// rounded edges can already have lost precision before the final dot product.
// Axis-aligned faces have no cancellation, so adjacent heights remain distinct.
double sectionProjection(const BoundaryPlane& boundary, Vector3Double span) {
    const double value = computeDotProduct(boundary.inward, span);
    const double magnitude =
        computeDotProduct(boundary.absoluteProductSums,
                          {std::abs(span.coordinateX), std::abs(span.coordinateY), std::abs(span.coordinateZ)});
    return std::abs(value) <= relativeUncertainty * magnitude ? 0 : value;
}

bool insideParallelFace(const SectionPlane& plane, Vector3Double normal, const BoundaryPlane& boundary) {
    // At a parallel face compare heights along the most stable coordinate.
    // Always use the same material corner with coarsest coordinate spacing,
    // independent of the query origin, direction or tile size.
    constexpr std::array axes{&Vector3Double::coordinateX, &Vector3Double::coordinateY, &Vector3Double::coordinateZ};
    const auto height = std::ranges::max(axes, {}, [&](auto axis) {
        return std::abs(boundary.inward.*axis);
    });
    const auto& corners = boundary.cornersMeters;
    const auto reference = std::ranges::max(corners, {}, [&](auto corner) {
        return std::abs(corner.*height);
    });
    const auto [lower, upper] = std::ranges::minmax(corners, {}, height);
    double projected = plane.originMeters.*height;
    for (const auto axis : axes) {
        if (axis != height) {
            projected = std::fma(normal.*axis / normal.*height, plane.originMeters.*axis - reference.*axis, projected);
        }
    }
    const double separation = projected - reference.*height;
    const double uncertainty = relativeUncertainty * (upper.*height - lower.*height);
    if (std::abs(separation) <= uncertainty) {
        return plane.positiveNormalSide == (computeDotProduct(boundary.inward, normal) > 0);
    }
    return (separation > 0) == (boundary.inward.*height > 0);
}

Polygon intersectPlane(const SectionPlane& plane, Vector3Double normal, const MaterialVolume& volume) {
    // Clip the query rectangle against each tetrahedral face in dimensionless section coordinates.
    Polygon polygon{{0, 0}, {1, 0}, {1, 1}, {0, 1}};
    Polygon next;
    for (const auto& boundary : volumePlanes(volume)) {
        const double horizontal = sectionProjection(boundary, plane.horizontalSpanMeters);
        const double vertical = sectionProjection(boundary, plane.verticalSpanMeters);
        if (horizontal == 0 && vertical == 0) {
            if (!insideParallelFace(plane, normal, boundary)) {
                return {};
            }
            continue;
        }
        const double offset =
            sectionProjection(boundary, subtractVectors(plane.originMeters, boundary.cornersMeters.front()));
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
    for (const auto point : candidates(*view, volumeBounds(rectangle))) {
        auto polygon = intersectPlane(plane, normal, view->fields->extents[point]);
        const double occupiedArea = area * polygonArea(polygon);
        if (occupiedArea > 0) {
            reading.patches.push_back({point, std::move(polygon), occupiedArea});
        }
    }
    return reading;
}
} // namespace derivean::world
