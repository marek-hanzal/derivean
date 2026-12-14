#include "moving-contact/fn/ContactLocation.hpp"
#include "matter-contact/fn/ContactPolygon.hpp"
#include "matter-section/fn/ExactPlaneGeometry.hpp"
#include <algorithm>
#include <span>

namespace derivean::world::moving {
namespace {
using Fraction = boost::multiprecision::cpp_rational;

Fraction crossingFraction(const Cubic& values) {
    // In the quadratic case the secant can miss a rational root of a rotating plane.
    const auto& start = values.front();
    const auto& end = values.back();
    const Integer cubic = end - 3 * values[2] + 3 * values[1] - start;
    const Integer quadratic = 3 * (values[2] - 2 * values[1] + start);
    if (cubic == 0 && quadratic != 0) {
        const Integer linear = 3 * (values[1] - start);
        const Integer discriminant = linear * linear - 4 * quadratic * start;
        // Opposite endpoint signs guarantee a real root with derivative opposed to the initial sign.
        const Integer root = sqrt(discriminant);
        if (root * root == discriminant) {
            return Fraction(-linear - start.sign() * root) / (2 * quadratic);
        }
    }
    return {abs(start), abs(start - end)};
}

std::optional<Fraction> meetingTime(const CornerPaths& paths, ContactAxis axis, Edge witness, const Fraction& lower,
                                    const Fraction& upper) {
    // At a vertex coincidence the gap vector itself vanishes, even for a rotating and stretching axis.
    for (std::size_t first = 0; first < 4; ++first) {
        for (std::size_t second = 4; second < 8; ++second) {
            if (representative(axis, first) != witness[0] || representative(axis, second) != witness[1]) {
                continue;
            }
            const auto gap = [&](std::size_t endpoint) {
                return faceDifference(exactPlanePosition(paths[second][endpoint]),
                                      exactPlanePosition(paths[first][endpoint]));
            };
            const auto beginning = gap(0), end = gap(1);
            if (faceDotProduct(beginning, end) >= 0 || faceCrossProduct(beginning, end) != ExactPosition{}) {
                continue;
            }
            const auto closure = faceDifference(beginning, end);
            Fraction time = faceDotProduct(beginning, closure) / faceDotProduct(closure, closure);
            if (time > lower && time < upper) {
                return time;
            }
        }
    }
    return {};
}

bool strictlySeparatedUntil(const AxisProjection& projection, int direction, const Fraction& fraction) {
    // All Bernstein basis functions are positive inside the prefix. At its end require a nonzero axis.
    bool nonzero = false;
    for (const auto& entry : projection.distances) {
        const auto prefix = prefixInterval(entry.second, fraction);
        if (prefix.front() == 0 || std::ranges::any_of(prefix, [&](const Integer& value) {
                return value.sign() == -direction;
            })) {
            return false;
        }
        nonzero |= prefix.back() != 0;
    }
    return nonzero;
}

std::optional<std::pair<Fraction, Edge>> firstCrossing(const CornerPaths& paths, const AxisProjection& projection,
                                                       int direction, const Fraction& lower, const Fraction& upper) {
    std::optional<std::pair<Fraction, Edge>> earliest;
    for (const auto& [edge, values] : projection.distances) {
        if (values.front() == 0) {
            if (lower == upper || values.back().sign() == -direction) {
                return std::pair{lower, edge};
            }
            // An opening or persistent corner does not set the time of a new crossing.
            continue;
        }
        if (lower == upper || values.back().sign() == direction) {
            continue;
        }
        const auto local = crossingFraction(values);
        if (prefixInterval(values, local).back() != 0) {
            const auto exact = meetingTime(paths, projection.axis, edge, lower, upper);
            if (exact && strictlySeparatedUntil(projection, direction, (*exact - lower) / (upper - lower))) {
                return std::pair{*exact, edge};
            }
        }
        const Fraction time = lower + (upper - lower) * local;
        if (!earliest || time < earliest->first) {
            earliest.emplace(time, edge);
        }
    }
    return earliest;
}

ContactPolygon support(std::span<const ExactPosition> corners, const ExactPosition& normal,
                       const ExactPosition& anchor) {
    // A nonzero secant residual can leave an older shared corner closer than the new crossing.
    // Keep only sites coplanar with the closing witness on each side.
    ContactPolygon feature;
    for (const auto& corner : corners) {
        if (faceDotProduct(faceDifference(corner, anchor), normal) == 0) {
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
    return contactGeometry::advance(feature.front(), direction, distance / lengthSquared);
}

bool reachable(const CornerPaths& paths, const ExactPosition& offset, const Fraction& span) {
    // Relative travel of any pair of material sites is a convex combination of corner-pair travels.
    const auto squared = faceDotProduct(offset, offset);
    std::array<ExactPosition, 8> displacements;
    std::ranges::transform(paths, displacements.begin(), [](const DirectedSegment& path) {
        return faceDifference(exactPlanePosition(path.back()), exactPlanePosition(path.front()));
    });
    for (const auto& first : std::span{displacements}.first<4>()) {
        for (const auto& second : std::span{displacements}.last<4>()) {
            const auto relative = faceDifference(second, first);
            if (squared <= span * span * faceDotProduct(relative, relative)) {
                return true;
            }
        }
    }
    return false;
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
        const auto [firstLower, firstUpper] = std::minmax(first.front(), first.back());
        const auto [secondLower, secondUpper] = std::minmax(second.front(), second.back());
        const auto& lower = std::max(firstLower, secondLower);
        const auto& upper = std::min(firstUpper, secondUpper);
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
    return {contactGeometry::advance(first.front(), firstEdge, numerator / denominator)};
}
} // namespace

std::optional<ContactInstant> contactLocation(const CornerPaths& paths, const AxisProjection& projection, int direction,
                                              double lower, const boost::multiprecision::cpp_rational& upper) {
    const auto start = rationalCoordinate(lower);
    const auto crossing = firstCrossing(paths, projection, direction, start, upper);
    if (!crossing) {
        return {};
    }
    const auto& [time, witness] = *crossing;
    std::array<ExactPosition, 8> corners;
    std::ranges::transform(paths, corners.begin(), [&](const DirectedSegment& path) {
        return contactGeometry::position(path, time);
    });
    const auto edgeAt = [&](Edge edge) {
        return faceDifference(corners[edge[1]], corners[edge[0]]);
    };
    const auto normal = faceCrossProduct(edgeAt(projection.axis.first), edgeAt(projection.axis.second));
    if (normal == ExactPosition{}) {
        return {};
    }
    auto first = support(std::span{corners}.first<4>(), normal, corners[witness[0]]);
    auto second = support(std::span{corners}.last<4>(), normal, corners[witness[1]]);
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
        offset = contactGeometry::advance({}, normal,
                                          faceDotProduct(faceDifference(second.front(), first.front()), normal) /
                                              faceDotProduct(normal, normal));
        for (auto& vertex : second) {
            vertex = faceDifference(vertex, offset);
        }
        polygon = sharedFeature(std::move(first), std::move(second));
    }
    if (polygon.empty() || (offset != ExactPosition{} && !reachable(paths, offset, upper - start))) {
        return std::nullopt;
    }
    const auto area = twiceContactAreaVector(polygon);
    const auto extremes = std::minmax_element(polygon.begin(), polygon.end());
    const auto center = area != ExactPosition{}
                            ? contactCentroid(polygon, area)
                            : contactGeometry::advance(
                                  *extremes.first, faceDifference(*extremes.second, *extremes.first), Fraction{1, 2});
    const auto unit = unitFaceNormal(normal);
    const Vector3Double outward{unit.coordinateX * direction, unit.coordinateY * direction,
                                unit.coordinateZ * direction};
    const double rounded = roundRationalToBinary64(time);
    const double bound = time == rationalCoordinate(rounded) ? rounded : lower;
    return ContactInstant{bound, center, std::move(polygon), outward, time, offset};
}

} // namespace derivean::world::moving
