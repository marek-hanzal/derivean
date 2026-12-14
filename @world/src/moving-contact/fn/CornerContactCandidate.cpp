#include "matter-section/fn/ExactPlaneGeometry.hpp"
#include "moving-contact/constant/ContactAxes.hpp"
#include "moving-contact/fn/SweptContact.hpp"
#include <algorithm>
#include <span>

namespace derivean::world::moving {
namespace {
boost::multiprecision::cpp_rational squaredDistance(const ExactPosition& first, const ExactPosition& second) {
    const auto offset = faceDifference(first, second);
    return faceDotProduct(offset, offset);
}

std::size_t closestCorner(std::span<const ExactPosition> corners, const ExactPosition& site) {
    const auto nearest = std::ranges::min_element(corners, {}, [&](const auto& corner) {
        return squaredDistance(corner, site);
    });
    return static_cast<std::size_t>(nearest - corners.begin());
}

std::optional<ExactPosition> incidentEdge(std::span<const ExactPosition> corners, const ExactPosition& site,
                                          const ExactPosition& tip) {
    const auto offset = faceDifference(site, tip);
    for (const auto& other : corners) {
        auto edge = faceDifference(other, tip);
        const auto projection = faceDotProduct(offset, edge);
        if (projection > 0 && projection < faceDotProduct(edge, edge) &&
            faceCrossProduct(offset, edge) == ExactPosition{}) {
            return edge;
        }
    }
    return {};
}

bool supports(std::span<const ExactPosition> corners, const ExactPosition& site, const ExactPosition& normal,
              int direction) {
    return std::ranges::all_of(corners, [&](const ExactPosition& corner) {
        return direction * faceDotProduct(faceDifference(corner, site), normal).sign() <= 0;
    });
}
} // namespace

std::optional<ContactInstant> cornerContactCandidate(const CornerPaths& paths, const ContactInstant& hit) {
    if (hit.sampleFraction <= 0 || hit.sampleFraction > 1 || hit.polygonMeters.size() != 1 ||
        hit.polygonMeters.front() != hit.positionMeters) {
        return {};
    }
    std::array<ExactPosition, 8> corners;
    std::array<ExactPosition, 8> travel;
    auto opposite = hit.positionMeters;
    for (std::size_t coordinate = 0; coordinate < 3; ++coordinate) {
        opposite[coordinate] += hit.secondOffsetMeters[coordinate];
    }
    for (std::size_t index = 0; index < paths.size(); ++index) {
        auto& current = corners[index];
        current = exactPlanePosition(paths[index].front());
        travel[index] = faceDifference(exactPlanePosition(paths[index].back()), current);
        for (std::size_t coordinate = 0; coordinate < 3; ++coordinate) {
            current[coordinate] += hit.sampleFraction * travel[index][coordinate];
        }
    }
    const auto first = std::span{corners}.first<4>();
    const auto second = std::span{corners}.last<4>();
    const auto firstIndex = closestCorner(first, hit.positionMeters);
    const auto secondIndex = closestCorner(second, opposite) + first.size();
    const auto& left = corners[firstIndex];
    const auto& right = corners[secondIndex];
    // Bound both site changes by the full residual, independently checked in contactLoads.
    // The witness must include a tip or lie on two crossing edges incident to the tips.
    const auto offset = faceDifference(right, left);
    const auto limit = faceDotProduct(offset, offset);
    if (squaredDistance(left, hit.positionMeters) > limit || squaredDistance(right, opposite) > limit) {
        return {};
    }
    if (left != hit.positionMeters && right != opposite) {
        const auto firstEdge = incidentEdge(first, hit.positionMeters, left);
        const auto secondEdge = incidentEdge(second, opposite, right);
        if (!firstEdge || !secondEdge || faceCrossProduct(*firstEdge, *secondEdge) == ExactPosition{}) {
            return {};
        }
    }
    const auto approach = faceDifference(travel[firstIndex], travel[secondIndex]);
    // Each owner can witness a different face at the same vertex. Order the owners
    // by relative travel of the two corners, which reverses exactly upon exchange.
    const auto dominant = std::ranges::max_element(approach, [](const auto& leftValue, const auto& rightValue) {
        return abs(leftValue) < abs(rightValue);
    });
    if (*dominant == 0) {
        return {};
    }
    const std::size_t offsetIndex = dominant->sign() < 0 ? 4 : 0;
    const auto edgeAt = [&](Edge edge) {
        return faceDifference(corners[(edge[1] + offsetIndex) % corners.size()],
                              corners[(edge[0] + offsetIndex) % corners.size()]);
    };
    for (const auto& axis : contactAxes) {
        const auto normal = faceCrossProduct(edgeAt(axis.first), edgeAt(axis.second));
        const int direction = faceDotProduct(approach, normal).sign();
        if (direction == 0 || !supports(first, left, normal, direction) ||
            !supports(second, right, normal, -direction)) {
            continue;
        }
        const auto unit = unitFaceNormal(normal);
        return ContactInstant{
            hit.timeFraction,
            left,
            {left},
            {direction * unit.coordinateX, direction * unit.coordinateY, direction * unit.coordinateZ},
            hit.sampleFraction,
            offset};
    }
    return {};
}
} // namespace derivean::world::moving
