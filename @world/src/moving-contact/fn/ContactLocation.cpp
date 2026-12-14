#include "moving-contact/fn/ContactLocation.hpp"
#include "matter-contact/fn/ContactPolygon.hpp"
#include "matter-section/fn/ExactPlaneGeometry.hpp"
#include <algorithm>
#include <span>

namespace derivean::world::moving {
namespace {
using Fraction = boost::multiprecision::cpp_rational;

ExactPosition advance(ExactPosition origin, const ExactPosition& displacement, const Fraction& fraction) {
    for (std::size_t coordinate = 0; coordinate < origin.size(); ++coordinate) {
        origin[coordinate] += fraction * displacement[coordinate];
    }
    return origin;
}

ExactPosition position(const DirectedSegment& path, const Fraction& time) {
    const auto start = exactPlanePosition(path.front());
    return advance(start, faceDifference(exactPlanePosition(path.back()), start), time);
}

std::optional<Fraction> firstCrossing(const AxisProjection& projection, int direction, const Fraction& lower,
                                      const Fraction& upper) {
    std::optional<Fraction> earliest;
    for (const auto& entry : projection.distances) {
        const auto& beginning = entry.second.front();
        const auto& end = entry.second.back();
        if (beginning == 0) {
            if (lower == upper || end.sign() == -direction) {
                return lower;
            }
            // An opening or persistent corner does not set the time of a new crossing.
            continue;
        }
        if (lower == upper || end.sign() == direction) {
            continue;
        }
        // Each secant is exact for relative translation. Several can cross in one binary64 spacing.
        const Fraction local{abs(beginning), abs(beginning - end)};
        if (!earliest || local < *earliest) {
            earliest = local;
        }
    }
    if (!earliest) {
        return {};
    }
    return lower + (upper - lower) * *earliest;
}

ContactPolygon support(std::span<const ExactPosition> corners, const ExactPosition& normal, int direction) {
    // At the selected time each side has its own exact support plane even for a nonzero secant residual.
    ContactPolygon feature{corners.front()};
    for (const auto& corner : corners.subspan(1)) {
        const int order = direction * faceDotProduct(faceDifference(corner, feature.front()), normal).sign();
        if (order > 0) {
            feature.clear();
        }
        if (order >= 0) {
            feature.push_back(corner);
        }
    }
    return feature;
}

ExactPosition closestPosition(const ContactPolygon& feature, const ExactPosition& other) {
    if (feature.size() == 1) {
        return feature.front();
    }
    const auto direction = faceDifference(feature.back(), feature.front());
    const auto distance = faceDotProduct(faceDifference(other, feature.front()), direction);
    const auto lengthSquared = faceDotProduct(direction, direction);
    if (distance <= 0) {
        return feature.front();
    }
    if (distance >= lengthSquared) {
        return feature.back();
    }
    return advance(feature.front(), direction, distance / lengthSquared);
}

ContactPolygon sharedFeature(ContactPolygon first, ContactPolygon second) {
    if (first.size() < second.size()) {
        first.swap(second);
    }
    if (second.empty() || first.size() > 3) {
        return {};
    }
    if (first.size() == 3) {
        return intersectContactPolygon(second, {first[0], first[1], first[2]});
    }
    const auto firstEdge = faceDifference(first.back(), first.front());
    const auto secondEdge = faceDifference(second.back(), second.front());
    const auto normal = faceCrossProduct(firstEdge, secondEdge);
    const auto offset = faceDifference(second.front(), first.front());
    if (normal == ExactPosition{}) {
        if (faceCrossProduct(offset, firstEdge) != ExactPosition{}) {
            return {};
        }
        if (first.back() < first.front()) {
            std::swap(first.front(), first.back());
        }
        if (second.back() < second.front()) {
            std::swap(second.front(), second.back());
        }
        const auto& lower = std::max(first.front(), second.front());
        const auto& upper = std::min(first.back(), second.back());
        if (upper < lower) {
            return {};
        }
        return {lower, upper};
    }
    const auto otherNumerator = faceDotProduct(faceCrossProduct(offset, firstEdge), normal);
    const auto numerator = faceDotProduct(faceCrossProduct(offset, secondEdge), normal);
    const auto denominator = faceDotProduct(normal, normal);
    if (numerator < 0 || numerator > denominator || otherNumerator < 0 || otherNumerator > denominator) {
        return {};
    }
    return {advance(first.front(), firstEdge, numerator / denominator)};
}
} // namespace

std::optional<ContactInstant> contactLocation(const CornerPaths& paths, const AxisProjection& projection, int direction,
                                              double lower, const boost::multiprecision::cpp_rational& upper) {
    const auto time = firstCrossing(projection, direction, rationalCoordinate(lower), upper);
    if (!time) {
        return {};
    }
    std::array<ExactPosition, 8> corners;
    std::ranges::transform(paths, corners.begin(), [&](const DirectedSegment& path) {
        return position(path, *time);
    });
    const auto edgeAt = [&](Edge edge) {
        return faceDifference(corners[edge[1]], corners[edge[0]]);
    };
    const auto normal = faceCrossProduct(edgeAt(projection.axis.first), edgeAt(projection.axis.second));
    if (normal == ExactPosition{}) {
        return {};
    }
    auto first = support(std::span{corners}.first<4>(), normal, direction);
    auto second = support(std::span{corners}.last<4>(), normal, -direction);
    ExactPosition offset;
    ContactPolygon polygon;
    if (first.size() + second.size() <= 3) {
        // At an edge-vertex root a secant need not place the vertex exactly on the line.
        // Evaluate each side on its own support, retaining the entire residual.
        const auto left = closestPosition(first, second.front());
        const auto right = closestPosition(second, left);
        polygon.push_back(left);
        offset = faceDifference(right, left);
    } else {
        offset = advance({}, normal,
                         faceDotProduct(faceDifference(second.front(), first.front()), normal) /
                             faceDotProduct(normal, normal));
        for (auto& vertex : second) {
            vertex = faceDifference(vertex, offset);
        }
        polygon = sharedFeature(std::move(first), std::move(second));
    }
    if (polygon.empty()) {
        return std::nullopt;
    }
    const auto area = twiceContactAreaVector(polygon);
    const auto extremes = std::minmax_element(polygon.begin(), polygon.end());
    const auto center =
        area != ExactPosition{}
            ? contactCentroid(polygon, area)
            : advance(*extremes.first, faceDifference(*extremes.second, *extremes.first), Fraction{1, 2});
    const auto unit = unitFaceNormal(normal);
    const double rounded = roundRationalToBinary64(*time);
    return ContactInstant{*time == rationalCoordinate(rounded) ? rounded : lower,
                          center,
                          std::move(polygon),
                          {unit.coordinateX * direction, unit.coordinateY * direction, unit.coordinateZ * direction},
                          *time,
                          offset};
}

std::vector<std::pair<ExactPosition, ExactPosition>> projectedContactSites(const CornerPaths& paths,
                                                                           const ContactInstant& instant) {
    const auto normal = exactPlanePosition(instant.unitNormalFromFirst);
    const auto facing = [&](std::size_t owner, int direction) {
        std::array<ExactPosition, 4> corners;
        for (std::size_t corner = 0; corner < 4; ++corner) {
            corners[corner] = position(paths[owner * 4 + corner], instant.sampleFraction);
        }
        std::vector<std::pair<ContactTriangle, ExactPosition>> result;
        for (std::size_t corner = 0; corner < 4; ++corner) {
            ContactTriangle face{corners[corner], corners[(corner + 1) % 4], corners[(corner + 2) % 4]};
            auto area = faceCrossProduct(faceDifference(face[1], face[0]), faceDifference(face[2], face[0]));
            const auto height = faceDotProduct(area, faceDifference(corners[(corner + 3) % 4], face[0]));
            const auto scale = faceDotProduct(area, normal);
            // The outward side must face the other owner. A parallel ray contributes no projected area.
            if (scale != 0 && scale.sign() == -direction * height.sign()) {
                for (auto& component : area) {
                    component /= scale;
                }
                result.emplace_back(std::move(face), std::move(area));
            }
        }
        return result;
    };
    // Clip the projection onto each first face, then lift each vertex back to its own second face.
    // The normalized plane covector gives the ray parameter directly, without rounding either site.
    const auto secondFaces = facing(1, -1);
    std::vector<std::pair<ExactPosition, ExactPosition>> result;
    for (const auto& [first, firstPlane] : facing(0, 1)) {
        for (const auto& [second, secondPlane] : secondFaces) {
            ContactPolygon projected;
            for (const auto& point : second) {
                projected.push_back(
                    advance(point, normal, faceDotProduct(firstPlane, faceDifference(first[0], point))));
            }
            for (const auto& point : intersectContactPolygon(projected, first)) {
                const auto height = faceDotProduct(secondPlane, faceDifference(second[0], point));
                result.emplace_back(point, advance(point, normal, height));
            }
        }
    }
    std::ranges::sort(result);
    result.erase(std::unique(result.begin(), result.end()), result.end());
    return result;
}
} // namespace derivean::world::moving
