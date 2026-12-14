#pragma once
#include "gravity-interaction/constant/GravityQuadrature.hpp"
#include "gravity-interaction/fn/IntegrateRegion.hpp"
#include "gravity-slender/schema/Crossing.hpp"
#include <optional>

namespace derivean::simulation::gravity::slender {
inline SlenderAxis longestAxis(const GravityBody& body) {
    const auto& corners = body.centeredVolume.cornersMeters;
    const auto edge = longestEdge(corners);
    const auto difference = subtractVectors(corners[edge[1]], corners[edge[0]]);
    const double length = computeVectorLength(difference);
    SlenderAxis axis{scaleVector(difference, 1 / length),
                     scaleVector(addVectors(corners[edge[0]], corners[edge[1]]), 0.5),
                     0.5 * length,
                     {}};
    std::size_t next = 0;
    for (std::size_t index = 0; index < corners.size(); ++index) {
        if (index != edge[0] && index != edge[1]) {
            axis.oppositeEdgeMeters[next++] = corners[index];
        }
    }
    return axis;
}

// A volume rule does not sample filaments shorter than this fraction of the full edge.
inline constexpr double shortestSampledFraction = [] {
    double shortest = 1;
    const auto visit = [&](const auto& rule) {
        for (const auto& node : rule) {
            shortest = std::min(shortest, node.coordinates[0] + node.coordinates[1]);
        }
    };
    visit(volumeDegreeFive);
    visit(volumeDegreeSix);
    return shortest;
}();

inline std::optional<Crossing> crossing(const GravityBody& first, const GravityBody& second) {
    const auto left = longestAxis(first);
    const auto right = longestAxis(second);
    const auto product = computeCrossProduct(left.direction, right.direction);
    const double sine = computeVectorLength(product);
    if (!(sine > 0)) {
        return {};
    }
    const auto normal = scaleVector(product, 1 / sine);
    const auto firstOutward = computeCrossProduct(right.direction, normal);
    const auto secondOutward = computeCrossProduct(normal, left.direction);
    const auto separation = subtractVectors(second.centroidMeters, first.centroidMeters);
    const auto between = addVectors(separation, subtractVectors(right.midpointMeters, left.midpointMeters));
    const double firstReach = sine * left.halfLengthMeters - std::abs(computeDotProduct(between, firstOutward));
    const double secondReach = sine * right.halfLengthMeters - std::abs(computeDotProduct(between, secondOutward));
    const double widthLimit = shortestSampledFraction * std::min(firstReach, secondReach);
    const auto height = computeDotProduct(between, normal);
    if (!(std::abs(height) < widthLimit)) {
        return {};
    }
    const auto support = [&](const SlenderAxis& axis, double sign) {
        double advance = 0;
        for (const auto corner : axis.oppositeEdgeMeters) {
            const auto displacement = subtractVectors(corner, axis.midpointMeters);
            const auto transverse = computeCrossProduct(displacement, axis.direction);
            if (computeVectorLength(transverse) > widthLimit) {
                return std::numeric_limits<double>::infinity();
            }
            advance = std::max(advance, sign * computeDotProduct(displacement, normal));
        }
        return advance;
    };
    const double orientation = std::copysign(1.0, height);
    if (!(support(left, orientation) + support(right, -orientation) < std::abs(height))) {
        return {};
    }
    return Crossing{left,
                    right,
                    separation,
                    normal,
                    firstOutward,
                    secondOutward,
                    computeDotProduct(left.direction, right.direction),
                    sine};
}
} // namespace derivean::simulation::gravity::slender
