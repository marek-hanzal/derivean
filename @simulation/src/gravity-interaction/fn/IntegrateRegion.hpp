#pragma once
#include "gravity-interaction/fn/InteractionArithmetic.hpp"
#include "gravity-interaction/schema/GravityRegion.hpp"
#include <expected>
#include <limits>
#include <queue>
#include <string>

namespace derivean::simulation::gravity {
inline constexpr double geometryTieMargin = 64 * std::numeric_limits<double>::epsilon();

template <std::size_t cornerCount> auto longestEdge(const std::array<world::Vector3Double, cornerCount>& corners) {
    std::array<std::size_t, 2> edge{};
    double maximumSquaredLength = 0;
    for (std::size_t first = 0; first < cornerCount; ++first) {
        for (std::size_t second = first + 1; second < cornerCount; ++second) {
            const double lengthSquared = computeVectorLengthSquared(subtractVectors(corners[first], corners[second]));
            // Keep the earlier edge if a rigid rotation rounds a length tie in the opposite direction.
            if (lengthSquared > maximumSquaredLength * (1 + geometryTieMargin)) {
                maximumSquaredLength = lengthSquared;
                edge = {first, second};
            }
        }
    }
    return edge;
}

template <std::size_t cornerCount, typename Evaluate, typename CoarseRule, typename FineRule>
std::expected<GravityInteraction, std::string> integrateRegion(
    const GravityBody& first, const GravityBody& second, const std::array<world::Vector3Double, cornerCount>& corners,
    const Evaluate& evaluate, const CoarseRule& coarseRule, const FineRule& fineRule) {
    using Region = GravityRegion<cornerCount>;
    const auto lessUncertain = [](const Region& left, const Region& right) {
        // The heap only schedules work. Keep equivalent refinements together when the
        // last bits of symmetric errors differ. The stopping test uses the full changes.
        constexpr double prioritySpacing = integrationTolerance / (1U << 20);
        return std::round(left.difference / prioritySpacing) < std::round(right.difference / prioritySpacing);
    };
    std::priority_queue<Region, std::vector<Region>, decltype(lessUncertain)> pending;
    GravityInteraction scale{};
    GravityInteraction total{};
    double summedDifference = 0;
    auto insert = [&](const auto& vertices, double fraction) -> std::expected<void, std::string> {
        auto coarse = evaluate(vertices, coarseRule);
        if (!coarse) {
            return std::unexpected(coarse.error());
        }
        auto fine = evaluate(vertices, fineRule);
        if (!fine) {
            return std::unexpected(fine.error());
        }
        if (!resolvedNumbers(*coarse) || !resolvedNumbers(*fine)) {
            return std::unexpected("Unrepresentable gravity quadrature");
        }
        if (fraction == 1) {
            scale = *fine;
        }
        const double difference = fraction * interactionDifference(*coarse, *fine, first, second, scale);
        if (!std::isfinite(difference)) {
            return std::unexpected("Unresolved gravity quadrature scale");
        }
        accumulateInteraction(total, *fine, fraction);
        summedDifference += difference;
        if (fraction < 1 || summedDifference > integrationTolerance) {
            pending.push({vertices, fraction, *fine, difference});
        }
        return {};
    };

    if (auto result = insert(corners, 1); !result) {
        return std::unexpected(result.error());
    }
    // Bisect only the region contributing most to the sum of absolute changes.
    constexpr std::size_t maximumRegions = 512;
    while (summedDifference > integrationTolerance) {
        if (pending.size() >= maximumRegions) {
            return std::unexpected("Gravity integration did not converge within the refinement budget");
        }
        auto region = pending.top();
        pending.pop();
        accumulateInteraction(total, region.integral, -region.fraction);
        summedDifference -= region.difference;
        const auto edge = longestEdge(region.cornersMeters);
        const auto midpoint =
            scaleVector(addVectors(region.cornersMeters[edge[0]], region.cornersMeters[edge[1]]), 0.5);
        for (const auto endpoint : edge) {
            auto child = region.cornersMeters;
            child[endpoint] = midpoint;
            if (auto result = insert(child, 0.5 * region.fraction); !result) {
                return std::unexpected(result.error());
            }
        }
    }
    return total;
}
} // namespace derivean::simulation::gravity
