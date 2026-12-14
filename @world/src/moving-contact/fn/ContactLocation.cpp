#include "moving-contact/fn/ContactLocation.hpp"
#include "matter-contact/fn/ContactPolygon.hpp"
#include "matter-section/fn/ExactPlaneGeometry.hpp"
#include <algorithm>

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
    if (second.size() == 1) {
        return second;
    }
    const auto firstEdge = faceDifference(first.back(), first.front());
    const auto secondEdge = faceDifference(second.back(), second.front());
    const auto normal = faceCrossProduct(firstEdge, secondEdge);
    if (normal == ExactPosition{}) {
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
    const auto offset = faceDifference(second.front(), first.front());
    const auto numerator = faceDotProduct(faceCrossProduct(offset, secondEdge), normal);
    const auto denominator = faceDotProduct(normal, normal);
    if (numerator < 0 || numerator > denominator) {
        return {};
    }
    return {advance(first.front(), firstEdge, numerator / denominator)};
}
} // namespace

std::optional<ContactInstant> contactLocation(const CornerPaths& paths, const AxisProjection& projection, int direction,
                                              double lower, double upper) {
    const auto axis = projection.axis;
    const auto start = rationalCoordinate(lower);
    Fraction time = start;
    std::array<bool, 8> support{};
    for (const auto& [edge, values] : projection.distances) {
        const auto& beginning = values.front();
        const auto& end = values.back();
        if (beginning != 0 && (lower == upper || end.sign() == direction)) {
            continue;
        }
        support[edge[0]] = support[edge[1]] = true;
        if (beginning != 0) {
            // Secant inside a one-spacing bracket. Exact for relative translation.
            const Fraction local{abs(beginning), abs(beginning - end)};
            time = start + (rationalCoordinate(upper) - start) * local;
        }
    }
    const auto edgeAt = [&](Edge edge) {
        return faceDifference(position(paths[edge[1]], time), position(paths[edge[0]], time));
    };
    const auto normal = faceCrossProduct(edgeAt(axis.first), edgeAt(axis.second));
    if (normal == ExactPosition{}) {
        return {};
    }
    ContactPolygon first, second;
    for (std::size_t index = 0; index < paths.size(); ++index) {
        if (support[axis.representative(index)]) {
            (index < 4 ? first : second).push_back(position(paths[index], time));
        }
    }
    if (first.empty() || second.empty()) {
        return {};
    }
    // Project the last fraction's residual onto the first supporting plane for this location read alone.
    for (auto& vertex : second) {
        const auto distance = faceDotProduct(faceDifference(first.front(), vertex), normal);
        vertex = advance(vertex, normal, distance / faceDotProduct(normal, normal));
    }
    auto polygon = sharedFeature(std::move(first), std::move(second));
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
    return ContactInstant{time == rationalCoordinate(upper) ? upper : lower,
                          center,
                          std::move(polygon),
                          {unit.coordinateX * direction, unit.coordinateY * direction, unit.coordinateZ * direction}};
}
} // namespace derivean::world::moving
