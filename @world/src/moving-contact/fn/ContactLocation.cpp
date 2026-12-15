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
    Integer start = values.front();
    Integer end = values.back();
    Integer cubic = end - 3 * values[2] + 3 * values[1] - start;
    Integer quadratic = 3 * (values[2] - 2 * values[1] + start);
    if (start == 0) {
        // An opening root at the lower bound is not the closing root. Divide by u or u².
        start = 3 * (values[1] == 0 ? values[2] : values[1]);
        quadratic = values[1] == 0 ? Integer{} : cubic;
        cubic = 0;
    } else if (end == 0 && cubic != 0) {
        // Divide by 1-u to retain any earlier closure. The quotient ends at -p'(1).
        end = 3 * values[2];
        quadratic = -cubic;
        cubic = 0;
    }
    if (cubic == 0 && quadratic != 0) {
        const Integer linear = end - quadratic - start;
        const Integer discriminant = linear * linear - 4 * quadratic * start;
        // Equal signs after division can only hide a crossing at an interior extremum.
        const bool sameSign = start.sign() == end.sign();
        if (sameSign && (discriminant < 0 || linear.sign() != -start.sign() ||
                         Integer(linear + 2 * quadratic).sign() != start.sign())) {
            return 1;
        }
        const Integer root = sqrt(discriminant);
        if (root * root == discriminant) {
            return Fraction(-linear - start.sign() * root) / (2 * quadratic);
        }
        if (sameSign) {
            // The secant from zero to the extremum -linear/(2 quadratic) vanishes here.
            return Fraction(-2 * start) / linear;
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

Fraction upperCrossingBound(const Cubic& values, int direction) {
    // -f' is bounded above by its largest Bernstein ordinate M for f signed towards separation.
    // Thus f(u) <= f(1) + M (1-u). Probe on the closing side of the root.
    Integer maximum = 0;
    for (std::size_t index = 1; index < values.size(); ++index) {
        const Integer drop = direction * (values[index - 1] - values[index]);
        maximum = std::max(maximum, drop);
    }
    return 1 + Fraction(direction * values.back()) / (3 * maximum);
}

std::optional<std::pair<Fraction, Edge>> firstCrossing(const CornerPaths& paths, const AxisProjection& projection,
                                                       int direction, const Fraction& lower, const Fraction& upper) {
    std::optional<std::pair<Fraction, Edge>> earliest;
    for (const auto& [edge, values] : projection.distances) {
        if (lower == upper && values.front() == 0) {
            return std::pair{lower, edge};
        }
        // With two zero endpoints the sign inside is that of (1-u)b1 + u b2.
        if (lower == upper || values.back().sign() == direction ||
            (values.front() == 0 && values.back() == 0 && values[1].sign() * values[2].sign() >= 0)) {
            continue;
        }
        auto local = crossingFraction(values);
        const int residual = prefixInterval(values, local).back().sign();
        if (residual != 0) {
            const auto exact = meetingTime(paths, projection.axis, edge, lower, upper);
            if (exact && strictlySeparatedUntil(projection, direction, (*exact - lower) / (upper - lower))) {
                return std::pair{*exact, edge};
            }
            if (residual == direction && values.back().sign() == -direction) {
                local = upperCrossingBound(values, direction);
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
        if (lower == upper) {
            return {lower};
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

std::optional<std::pair<ContactInstant, Edge>> contactLocation(const CornerPaths& paths,
                                                               const AxisProjection& projection, int direction,
                                                               double lower, const Fraction& upper) {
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
    // A secant may leave a normal gap. A tangential gap means the two features miss each other.
    const auto offset = contactGeometry::advance({}, normal,
                                                 faceDotProduct(faceDifference(second.front(), first.front()), normal) /
                                                     faceDotProduct(normal, normal));
    for (auto& vertex : second) {
        vertex = faceDifference(vertex, offset);
    }
    auto polygon = sharedFeature(std::move(first), std::move(second));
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
    return std::pair{ContactInstant{bound, center, std::move(polygon), outward, time, offset}, witness};
}

} // namespace derivean::world::moving
