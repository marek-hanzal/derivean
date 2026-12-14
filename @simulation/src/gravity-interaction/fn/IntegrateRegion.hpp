#pragma once
#include "gravity-interaction/fn/InteractionArithmetic.hpp"
#include "gravity-interaction/schema/GravityRegion.hpp"
#include <cmath>
#include <expected>
#include <limits>
#include <string>
#include <vector>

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
    const auto measure = [&](const auto& vertices, double fraction) -> std::expected<Region, std::string> {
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
        return Region{vertices, fraction, *coarse, *fine};
    };

    const auto initial = measure(corners, 1);
    if (!initial) {
        return std::unexpected(initial.error());
    }
    const double initialDifference =
        interactionDifference(initial->coarse, initial->fine, first, second, initial->fine);
    if (!std::isfinite(initialDifference)) {
        return std::unexpected("Unresolved gravity quadrature scale");
    }
    if (initialDifference <= integrationTolerance) {
        return initial->fine;
    }

    constexpr std::size_t maximumRegions = 512;
    std::vector<Region> regions{*initial};
    std::size_t selected = 0;
    while (regions.size() < maximumRegions) {
        const auto parent = regions[selected];
        const auto edge = longestEdge(parent.cornersMeters);
        const auto midpoint =
            scaleVector(addVectors(parent.cornersMeters[edge[0]], parent.cornersMeters[edge[1]]), 0.5);
        for (const auto endpoint : edge) {
            auto cornersMeters = parent.cornersMeters;
            cornersMeters[endpoint] = midpoint;
            const auto child = measure(cornersMeters, 0.5 * parent.fraction);
            if (!child) {
                return std::unexpected(child.error());
            }
            if (endpoint == edge[0]) {
                regions[selected] = *child;
            } else {
                regions.push_back(*child);
            }
        }

        // Sum only live estimates. Subtracting a large obsolete parent can erase its children's contributions.
        GravityInteraction total{};
        for (const auto& region : regions) {
            accumulateInteraction(total, region.fine, region.fraction);
        }
        if (!resolvedNumbers(total)) {
            return std::unexpected("Unrepresentable gravity integral");
        }

        // A split changes the scale even for untouched regions. Only the choice of the next split is rounded.
        constexpr double prioritySpacing = integrationTolerance * 0x1p-20;
        double highestPriority = -1;
        double summedDifference = 0;
        for (std::size_t index = 0; index < regions.size(); ++index) {
            const auto& region = regions[index];
            const double difference =
                region.fraction * interactionDifference(region.coarse, region.fine, first, second, total);
            summedDifference += difference;
            const double priority = std::round(difference / prioritySpacing);
            if (priority > highestPriority) {
                highestPriority = priority;
                selected = index;
            }
        }
        if (!std::isfinite(summedDifference)) {
            return std::unexpected("Unresolved gravity quadrature scale");
        }
        if (summedDifference <= integrationTolerance) {
            return total;
        }
    }
    return std::unexpected("Gravity integration did not converge within the refinement budget");
}
} // namespace derivean::simulation::gravity
