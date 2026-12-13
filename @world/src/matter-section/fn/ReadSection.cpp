#include "matter-section/fn/ReadSection.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include <limits>

namespace derivean::world {
Vector3Double sectionPosition(const SectionPlane& plane, SectionCoordinate coordinate) {
    return addVectors(plane.originMeters, addVectors(scaleVector(plane.horizontalSpanMeters, coordinate.horizontal),
                                                     scaleVector(plane.verticalSpanMeters, coordinate.vertical)));
}

namespace {
using Polygon = std::vector<SectionCoordinate>;

// A plane reconstructed from rounded corners can leave a cancellation residual when
// projected onto a parallel span. Bound the dot product error by its own absolute terms.
// Axis-aligned faces have no cancellation, so adjacent representable heights remain distinct.
double sectionProjection(Vector3Double inward, Vector3Double span) {
    const double value = computeDotProduct(inward, span);
    const double magnitude = std::abs(inward.coordinateX * span.coordinateX) +
                             std::abs(inward.coordinateY * span.coordinateY) +
                             std::abs(inward.coordinateZ * span.coordinateZ);
    return std::abs(value) <= 16 * std::numeric_limits<double>::epsilon() * magnitude ? 0 : value;
}

Polygon intersectPlane(const SectionPlane& plane, Vector3Double side, const MaterialVolume& volume) {
    // Clip the query rectangle against each tetrahedral face in dimensionless section coordinates.
    Polygon polygon{{0, 0}, {1, 0}, {1, 1}, {0, 1}};
    Polygon next;
    for (const auto& boundary : volumePlanes(volume)) {
        const double offset = sectionProjection(boundary.inward, subtractVectors(plane.originMeters, boundary.origin));
        const double horizontal = sectionProjection(boundary.inward, plane.horizontalSpanMeters);
        const double vertical = sectionProjection(boundary.inward, plane.verticalSpanMeters);
        if (horizontal == 0 && vertical == 0 && offset == 0) {
            if (computeDotProduct(boundary.inward, side) < 0) {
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
    const auto normal = computeCrossProduct(plane.horizontalSpanMeters, plane.verticalSpanMeters);
    const double area = computeVectorLength(normal);
    if (!view || !std::isfinite(area) || !(area > 0)) {
        return std::unexpected("section requires a committed state and two independent spans");
    }
    const auto side = plane.positiveNormalSide ? normal : scaleVector(normal, -1);
    const MaterialVolume rectangle{{plane.originMeters, sectionPosition(plane, {1, 0}), sectionPosition(plane, {1, 1}),
                                    sectionPosition(plane, {0, 1})}};
    for (const auto& position : rectangle.cornersMeters) {
        if (!finitePosition(position)) {
            return std::unexpected("non-finite section corner");
        }
    }
    SectionReading reading{view->fields, plane, {}};
    for (const auto point : candidates(*view, volumeBounds(rectangle))) {
        auto polygon = intersectPlane(plane, side, view->fields->extents[point]);
        const double occupiedArea = area * polygonArea(polygon);
        if (occupiedArea > 0) {
            reading.patches.push_back({point, std::move(polygon), occupiedArea});
        }
    }
    return reading;
}
} // namespace derivean::world
