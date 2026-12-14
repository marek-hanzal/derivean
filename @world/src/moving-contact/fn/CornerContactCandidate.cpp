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

const ExactPosition& closestCorner(std::span<const ExactPosition> corners, const ExactPosition& site) {
    return *std::ranges::min_element(corners, {}, [&](const auto& corner) {
        return squaredDistance(corner, site);
    });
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
    auto opposite = hit.positionMeters;
    for (std::size_t coordinate = 0; coordinate < 3; ++coordinate) {
        opposite[coordinate] += hit.secondOffsetMeters[coordinate];
    }
    for (std::size_t index = 0; index < paths.size(); ++index) {
        auto& current = corners[index];
        current = exactPlanePosition(paths[index].front());
        const auto displacement = faceDifference(exactPlanePosition(paths[index].back()), current);
        for (std::size_t coordinate = 0; coordinate < 3; ++coordinate) {
            current[coordinate] += hit.sampleFraction * displacement[coordinate];
        }
    }
    const auto first = std::span{corners}.first<4>();
    const auto second = std::span{corners}.last<4>();
    const auto& left = closestCorner(first, hit.positionMeters);
    const auto& right = closestCorner(second, opposite);
    // Anchor the pair at an actual incident vertex. Bound the movement of the other site by
    // the full residual which contactLoads must independently accept (docs/motion-boost.md).
    const auto offset = faceDifference(right, left);
    const auto limit = faceDotProduct(offset, offset);
    if ((left != hit.positionMeters && right != opposite) || squaredDistance(left, hit.positionMeters) > limit ||
        squaredDistance(right, opposite) > limit) {
        return {};
    }
    const auto original = exactPlanePosition(hit.unitNormalFromFirst);
    // Enumerate faces and edge pairs from the negative side of the dominant component.
    // Reversing the owners and normal then preserves the order of the physical axes.
    const auto dominant = std::ranges::max_element(original, [](const auto& leftValue, const auto& rightValue) {
        return abs(leftValue) < abs(rightValue);
    });
    const std::size_t offsetIndex = dominant->sign() < 0 ? 4 : 0;
    const auto edgeAt = [&](Edge edge) {
        return faceDifference(corners[(edge[1] + offsetIndex) % corners.size()],
                              corners[(edge[0] + offsetIndex) % corners.size()]);
    };
    for (const auto& axis : contactAxes) {
        const auto normal = faceCrossProduct(edgeAt(axis.first), edgeAt(axis.second));
        const int direction = faceDotProduct(original, normal).sign();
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
