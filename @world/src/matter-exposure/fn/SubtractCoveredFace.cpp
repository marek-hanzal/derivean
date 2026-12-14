#include "matter-exposure/fn/SubtractCoveredFace.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "material-geometry/fn/RoundRational.hpp"
#include "material-geometry/fn/ScaledInteger.hpp"
#include <algorithm>

namespace derivean::world {
namespace {
// Boost rational arithmetic preserves the exact projected coverage of the original binary64 faces,
// including a shared interface with a different diagonal on each side.
using Rational = boost::multiprecision::cpp_rational;
using ProjectedPoint = std::array<Rational, 2>;
using Polygon = std::vector<ProjectedPoint>;

struct HalfPlane {
    Rational offset;
    Rational across;
    Rational up;
};

Rational valueAt(const HalfPlane& plane, const ProjectedPoint& point) {
    return plane.offset + plane.across * point[0] + plane.up * point[1];
}

Polygon clip(const Polygon& polygon, const HalfPlane& plane, bool inside = true) {
    Polygon clipped;
    for (std::size_t corner = 0; corner < polygon.size(); ++corner) {
        const auto& start = polygon[corner];
        const auto& end = polygon[(corner + 1) % polygon.size()];
        const auto startValue = valueAt(plane, start);
        const auto endValue = valueAt(plane, end);
        if (inside ? startValue >= 0 : startValue <= 0) {
            clipped.push_back(start);
        }
        if (startValue.sign() * endValue.sign() < 0) {
            const Rational fraction = startValue / (startValue - endValue);
            clipped.push_back({start[0] + fraction * (end[0] - start[0]), start[1] + fraction * (end[1] - start[1])});
        }
    }
    return clipped;
}

Rational twiceArea(const ProjectedPoint& first, const ProjectedPoint& second, const ProjectedPoint& third) {
    return (second[0] - first[0]) * (third[1] - first[1]) - (second[1] - first[1]) * (third[0] - first[0]);
}

bool hasArea(const Polygon& polygon) {
    for (std::size_t corner = 2; corner < polygon.size(); ++corner) {
        if (twiceArea(polygon.front(), polygon[corner - 1], polygon[corner]) != 0) {
            return true;
        }
    }
    return false;
}

std::array<HalfPlane, 3> triangleEdges(const Polygon& triangle) {
    std::array<HalfPlane, 3> edges;
    const int direction = twiceArea(triangle[0], triangle[1], triangle[2]).sign();
    for (std::size_t corner = 0; corner < triangle.size(); ++corner) {
        const auto& start = triangle[corner];
        const auto& end = triangle[(corner + 1) % triangle.size()];
        const Rational across = direction * (start[1] - end[1]);
        const Rational up = direction * (end[0] - start[0]);
        edges[corner] = {-across * start[0] - up * start[1], across, up};
    }
    return edges;
}

Polygon projectedTriangle(const BoundaryPlane& face, Vector3Double origin, std::size_t heightAxis) {
    const auto across = coordinateAxes[(heightAxis + 1) % coordinateAxes.size()];
    const auto up = coordinateAxes[(heightAxis + 2) % coordinateAxes.size()];
    Polygon triangle;
    for (auto corner : face.cornersMeters) {
        triangle.push_back({rationalCoordinate(corner.*across) - rationalCoordinate(origin.*across),
                            rationalCoordinate(corner.*up) - rationalCoordinate(origin.*up)});
    }
    return triangle;
}

HalfPlane faceHeight(const Polygon& triangle, const BoundaryPlane& face, Vector3Double origin, std::size_t heightAxis) {
    const auto height = coordinateAxes[heightAxis];
    const auto& first = triangle[0];
    const auto& second = triangle[1];
    const auto& third = triangle[2];
    const Rational firstHeight = rationalCoordinate(face.cornersMeters[0].*height) - rationalCoordinate(origin.*height);
    const Rational secondHeight =
        rationalCoordinate(face.cornersMeters[1].*height) - rationalCoordinate(face.cornersMeters[0].*height);
    const Rational thirdHeight =
        rationalCoordinate(face.cornersMeters[2].*height) - rationalCoordinate(face.cornersMeters[0].*height);
    const Rational determinant = twiceArea(first, second, third);
    const Rational across = (secondHeight * (third[1] - first[1]) - thirdHeight * (second[1] - first[1])) / determinant;
    const Rational up = ((second[0] - first[0]) * thirdHeight - (third[0] - first[0]) * secondHeight) / determinant;
    return {firstHeight - across * first[0] - up * first[1], across, up};
}

Polygon cropToBox(Polygon polygon, const HalfPlane& height, SpaceBox box, Vector3Double origin,
                  std::size_t heightAxis) {
    const auto relative = [&](Vector3Double position, std::size_t axis) -> Rational {
        const auto coordinate = coordinateAxes[axis % coordinateAxes.size()];
        return rationalCoordinate(position.*coordinate) - rationalCoordinate(origin.*coordinate);
    };
    const auto& lower = box.lowerMeters;
    const auto& upper = box.upperMeters;
    const std::array<HalfPlane, 6> sides{HalfPlane{-relative(lower, heightAxis + 1), 1, 0},
                                         {-relative(lower, heightAxis + 2), 0, 1},
                                         {relative(upper, heightAxis + 1), -1, 0},
                                         {relative(upper, heightAxis + 2), 0, -1},
                                         {height.offset - relative(lower, heightAxis), height.across, height.up},
                                         {relative(upper, heightAxis) - height.offset, -height.across, -height.up}};
    for (const auto& boundary : sides) {
        polygon = clip(polygon, boundary);
    }
    return polygon;
}

void subtractTriangle(std::vector<Polygon>& polygons, const Polygon& cover) {
    const auto edges = triangleEdges(cover);
    std::vector<Polygon> exposed;
    for (auto& polygon : polygons) {
        for (const auto& edge : edges) {
            if (std::ranges::none_of(polygon, [&](const auto& point) {
                    return valueAt(edge, point) > 0;
                })) {
                // A mere edge or point touching the cover contributes no hidden area.
                exposed.push_back(std::move(polygon));
                break;
            }
            auto outside = clip(polygon, edge, false);
            if (hasArea(outside)) {
                exposed.push_back(std::move(outside));
            }
            polygon = clip(polygon, edge);
            if (!hasArea(polygon)) {
                break;
            }
        }
    }
    polygons = std::move(exposed);
}
} // namespace

struct ExactExposedMatterSurface {
    Vector3Double originMeters;
    HalfPlane height;
    std::vector<Polygon> polygons;
};

ExposedMatterSurface subtractCoveredFace(std::uint32_t point, const BoundaryPlane& boundary, SpaceBox bounds,
                                         std::size_t heightAxis, SpaceBox region,
                                         std::span<const BoundaryPlane* const> oppositeFaces) {
    auto triangle = projectedTriangle(boundary, region.lowerMeters, heightAxis);
    const auto height = faceHeight(triangle, boundary, region.lowerMeters, heightAxis);
    const auto coordinate = coordinateAxes[heightAxis];
    const SectionInequality heightMeters{roundRationalToBinary64(height.offset), roundRationalToBinary64(height.across),
                                         roundRationalToBinary64(height.up), 0};
    ExposedMatterSurface surface{point,        bounds,
                                 heightAxis,   boundary.inward.*coordinate,
                                 heightMeters, std::hypot(1.0, heightMeters.horizontal, heightMeters.vertical),
                                 {},           {}};
    auto cropped = cropToBox(std::move(triangle), height, region, region.lowerMeters, heightAxis);
    if (!hasArea(cropped)) {
        return surface;
    }
    std::vector<Polygon> polygons;
    polygons.push_back(std::move(cropped));
    for (const auto* opposite : oppositeFaces) {
        subtractTriangle(polygons, projectedTriangle(*opposite, region.lowerMeters, heightAxis));
        if (polygons.empty()) {
            return surface;
        }
    }
    surface.polygons.reserve(polygons.size());
    for (const auto& polygon : polygons) {
        auto& exposed = surface.polygons.emplace_back();
        exposed.reserve(polygon.size());
        for (const auto& corner : polygon) {
            exposed.push_back({roundRationalToBinary64(corner[0]), roundRationalToBinary64(corner[1])});
        }
    }
    surface.exact = std::make_shared<ExactExposedMatterSurface>(region.lowerMeters, height, std::move(polygons));
    return surface;
}

bool hasSharedFaceArea(const BoundaryPlane& first, const BoundaryPlane& second, std::size_t heightAxis, SpaceBox box) {
    auto triangle = projectedTriangle(first, box.lowerMeters, heightAxis);
    const auto height = faceHeight(triangle, first, box.lowerMeters, heightAxis);
    auto contact = cropToBox(std::move(triangle), height, box, box.lowerMeters, heightAxis);
    if (first.cornersMeters != second.cornersMeters) {
        for (const auto& edge : triangleEdges(projectedTriangle(second, box.lowerMeters, heightAxis))) {
            contact = clip(contact, edge);
        }
    }
    return hasArea(contact);
}

double preciseHeightAbove(const ExposedMatterSurface& surface, double heightMeters) {
    const auto& exact = *surface.exact;
    const auto coordinate = coordinateAxes[surface.heightAxis];
    // Subtract the query height while the coefficients still have their exact scale.
    return roundRationalToBinary64(exact.height.offset + rationalCoordinate(exact.originMeters.*coordinate) -
                                   rationalCoordinate(heightMeters));
}

double preciseExposedArea(const ExposedMatterSurface& surface, SpaceBox box) {
    const auto& exact = *surface.exact;
    if (exact.height.across != 0 || exact.height.up != 0) {
        const auto across = coordinateAxes[(surface.heightAxis + 1) % coordinateAxes.size()];
        const auto up = coordinateAxes[(surface.heightAxis + 2) % coordinateAxes.size()];
        const auto height = coordinateAxes[surface.heightAxis];
        const auto atCorner = [&](bool maximum) {
            const auto acrossBound = (exact.height.across > 0) == maximum ? box.upperMeters : box.lowerMeters;
            const auto upBound = (exact.height.up > 0) == maximum ? box.upperMeters : box.lowerMeters;
            return valueAt(exact.height,
                           {rationalCoordinate(acrossBound.*across) - rationalCoordinate(exact.originMeters.*across),
                            rationalCoordinate(upBound.*up) - rationalCoordinate(exact.originMeters.*up)});
        };
        // At an oblique extremum the box and plane can share only a point or an edge.
        if (atCorner(true) <=
                rationalCoordinate(box.lowerMeters.*height) - rationalCoordinate(exact.originMeters.*height) ||
            atCorner(false) >=
                rationalCoordinate(box.upperMeters.*height) - rationalCoordinate(exact.originMeters.*height)) {
            return 0;
        }
    }
    Rational area = 0;
    for (const auto& polygon : exact.polygons) {
        const auto clipped = cropToBox(polygon, exact.height, box, exact.originMeters, surface.heightAxis);
        Rational twiceProjectedArea = 0;
        for (std::size_t corner = 2; corner < clipped.size(); ++corner) {
            twiceProjectedArea += twiceArea(clipped.front(), clipped[corner - 1], clipped[corner]);
        }
        area += abs(twiceProjectedArea) / 2;
    }
    return roundRationalToBinary64(area) * surface.areaScale;
}
} // namespace derivean::world
