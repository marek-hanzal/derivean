#include "world-interface-sector/fn/InterfaceSector.hpp"

#include "world-interface-sector/schema/InterfaceTriangle.hpp"
#include "world-volume/fn/Coordinates.hpp"

#include <numeric>

namespace derivean::world {
namespace {

// Checked inverse of surfaceIndex. columnAddress has a throwing contract.
std::optional<VolumeAddress> surfaceColumn(const WorldGrid& grid, std::uint32_t cellIndex) noexcept {
    const auto width = grid.panelWidth;
    const auto radius = grid.planetRadiusMeters;
    const auto count = grid.totalCellCount;
    if (width == 0 || width > planetPanelWidth || count != surfaceCellCount(width) || cellIndex >= count ||
        grid.cellPolygonCornerDirections.size() != count || grid.cellAreasSquareMeters.size() != count ||
        !(grid.cellAreasSquareMeters[cellIndex] > 0.) || !std::isfinite(grid.cellAreasSquareMeters[cellIndex]) ||
        !(radius > 0.) || !std::isnormal(radius * radius)) {
        return {};
    }
    const auto row = cellIndex / width;
    return VolumeAddress{row / width, {cellIndex % width, row % width, grid.transitionIntervals}};
}

InterfaceTriangle triangleAt(const VolumeBounds& bounds, unsigned side) noexcept {
    const unsigned across = side / 2;
    const unsigned along = 1 - across;
    return {(side % 2 ? bounds.upper : bounds.lower)[across], std::midpoint(bounds.lower[across], bounds.upper[across]),
            bounds.lower[along], bounds.upper[along]};
}

// Van Oosterom & Strackee (docs/credits.md), in the unnormalised form used by FaceStrata.
// On parallel panel cuts the absolute determinant is exactly base span times perpendicular
// distance. Form that product before projecting the rays so thin strips retain their area.
double triangleAngle(Vector3Double first, Vector3Double second, Vector3Double third, double determinant) noexcept {
    const double firstLength = computeVectorLength(first);
    const double secondLength = computeVectorLength(second);
    const double thirdLength = computeVectorLength(third);
    const double denominator = (firstLength * secondLength + computeDotProduct(first, second)) * thirdLength +
                               computeDotProduct(first, third) * secondLength +
                               computeDotProduct(second, third) * firstLength;
    return 2. * std::atan2(determinant, denominator);
}

double sectorArea(const InterfaceTriangle& triangle, double radius) noexcept {
    const auto [edge, apex, lower, upper] = triangle;
    return triangleAngle({edge, lower, 1.}, {edge, upper, 1.}, {apex, std::midpoint(lower, upper), 1.},
                         (upper - lower) * std::abs(apex - edge)) *
           radius * radius;
}

// Normalisation perturbs a non-zero tangent proportionally. A zero tangent
// remains exact, so retain tiny positive distances there.
double resolveEdge(double coordinate, double lower, double upper) noexcept {
    if (coordinate - lower <= projectionRoundoff * std::abs(lower)) {
        return lower;
    }
    if (upper - coordinate <= projectionRoundoff * std::abs(upper)) {
        return upper;
    }
    return coordinate;
}

// Keep distinct cuts one projection uncertainty apart in the significand of the
// advance. Smaller differences can reverse the order of the rounded solid angles.
// Relative spacing preserves small advances even at a zero tangent.
double resolvedFraction(double fraction) noexcept {
    int exponent{};
    const double significand = std::frexp(fraction, &exponent);
    return std::ldexp(std::round(significand / projectionRoundoff) * projectionRoundoff, exponent);
}

double coveredArea(const InterfaceTriangle& triangle, double coordinate, double radius, double area) noexcept {
    const auto [edge, apex, lower, upper] = triangle;
    const double middle = std::midpoint(lower, upper);
    const double height = std::abs(apex - edge);
    const double fraction = resolvedFraction(std::clamp((coordinate - edge) / (apex - edge), 0., 1.));
    if (fraction == 0. || fraction == 1.) {
        return fraction * area;
    }
    const double cut = std::lerp(edge, apex, fraction);
    const double advance = height * fraction;
    const double remaining = height * (1. - fraction);
    const double span = upper - lower;
    const double cutSpan = span * (1. - fraction);
    const Vector3Double cutLower{cut, middle - 0.5 * cutSpan, 1.};
    const Vector3Double cutUpper{cut, middle + 0.5 * cutSpan, 1.};
    // Measure the trapezoid directly near the base. Near the apex subtract only
    // the small remaining triangle, so the result approaches the same full area.
    if (advance < remaining) {
        const Vector3Double first{edge, lower, 1.}, second{edge, upper, 1.};
        const double startAngle = triangleAngle(first, second, cutLower, span * advance);
        const double endAngle = triangleAngle(cutLower, cutUpper, second, cutSpan * advance);
        return (startAngle + endAngle) * radius * radius;
    }
    return area - triangleAngle(cutLower, cutUpper, {apex, middle, 1.}, cutSpan * remaining) * radius * radius;
}

} // namespace

std::optional<InterfaceSector> interfaceSector(const WorldGrid& grid, std::uint32_t cellIndex, unsigned side) noexcept {
    const auto column = surfaceColumn(grid, cellIndex);
    if (!column || side >= 4) {
        return {};
    }
    const auto bounds = metricBounds(grid, column->block, volumeBounds(*column));
    const auto& corners = grid.cellPolygonCornerDirections[cellIndex];
    constexpr std::array<unsigned, 4> starts{3, 1, 0, 2};
    const auto start = starts[side];
    const auto chord = subtractVectors(corners[start], corners[(start + 1) % 4]);
    const double length = grid.planetRadiusMeters * (2. * std::asin(0.5 * computeVectorLength(chord)));
    if (!(length > 0.) || !std::isfinite(length)) {
        return {};
    }
    return InterfaceSector{sectorArea(triangleAt(bounds, side), grid.planetRadiusMeters), length};
}

std::optional<InterfacePosition> interfacePosition(const WorldGrid& grid, std::uint32_t cellIndex,
                                                   Vector3Double direction) noexcept {
    const auto column = surfaceColumn(grid, cellIndex);
    if (!column) {
        return {};
    }
    const auto axes = frameAxes(column->block);
    const double outward = projectAxis(direction, axes[2]);
    if (!(outward > 0.) || !std::isfinite(outward)) {
        return {};
    }
    const auto bounds = metricBounds(grid, column->block, volumeBounds(*column));
    std::array<double, 2> point{}, displacement{}, span{};
    for (unsigned axis = 0; axis < 2; ++axis) {
        const double coordinate = projectAxis(direction, axes[axis]) / outward;
        const double lower = bounds.lower[axis];
        const double upper = bounds.upper[axis];
        if (!(coordinate >= lower - projectionRoundoff && coordinate <= upper + projectionRoundoff)) {
            return {};
        }
        point[axis] = resolveEdge(coordinate, lower, upper);
        displacement[axis] = point[axis] - std::midpoint(lower, upper);
        span[axis] = upper - lower;
    }

    // Compare distances in units of each tangent span. Roundoff in either
    // component of a diagonal must not transfer its ownership to the higher side.
    const double uncertainty = projectionRoundoff * (span[0] + span[1]);
    const unsigned axis = std::abs(displacement[1]) * span[0] > std::abs(displacement[0]) * span[1] + uncertainty;
    const unsigned side = 2 * axis + (displacement[axis] > projectionRoundoff);
    const auto triangle = triangleAt(bounds, side);
    const double area = sectorArea(triangle, grid.planetRadiusMeters);
    const double cut = std::abs(displacement[axis]) <= projectionRoundoff ? triangle.apexAcross : point[axis];
    return InterfacePosition{side, coveredArea(triangle, cut, grid.planetRadiusMeters, area)};
}

std::optional<Vector3Double> interfaceDirection(const WorldGrid& grid, std::uint32_t cellIndex, unsigned side,
                                                double coveredAreaSquareMeters) noexcept {
    const auto column = surfaceColumn(grid, cellIndex);
    if (!column || side >= 4) {
        return {};
    }
    const auto bounds = metricBounds(grid, column->block, volumeBounds(*column));
    const auto triangle = triangleAt(bounds, side);
    const double area = sectorArea(triangle, grid.planetRadiusMeters);
    if (!(coveredAreaSquareMeters >= 0. && coveredAreaSquareMeters <= area)) {
        return {};
    }
    const double middle = std::midpoint(triangle.lowerAlong, triangle.upperAlong);
    const auto direction = [&](double cut) {
        return normalizeVector(side < 2 ? orientVector(column->block, cut, middle, 1.)
                                        : orientVector(column->block, middle, cut, 1.));
    };
    const auto axes = frameAxes(column->block);
    const unsigned axis = side / 2;
    double near = triangle.edgeAcross;
    double far = triangle.apexAcross;
    double nearArea = 0.;
    double farArea = area;
    if (coveredAreaSquareMeters == 0. || coveredAreaSquareMeters == area) {
        return direction(coveredAreaSquareMeters == 0. ? near : far);
    }
    for (;;) {
        const double cut = std::midpoint(near, far);
        if (cut == near || cut == far) {
            if (coveredAreaSquareMeters - nearArea <= farArea - coveredAreaSquareMeters) {
                return direction(nearArea == 0. ? triangle.edgeAcross : near);
            }
            return direction(far);
        }
        // Compare coordinates read back from unit rays, including the unresolved band at a shared edge.
        const auto ray = direction(cut);
        const double coordinate = projectAxis(ray, axes[axis]) / projectAxis(ray, axes[2]);
        const double resolved = resolveEdge(coordinate, bounds.lower[axis], bounds.upper[axis]);
        const double measure = coveredArea(triangle, resolved, grid.planetRadiusMeters, area);
        if (measure == coveredAreaSquareMeters) {
            return ray;
        }
        if (measure < coveredAreaSquareMeters) {
            near = cut;
            nearArea = measure;
        } else {
            far = cut;
            farArea = measure;
        }
    }
}

} // namespace derivean::world
