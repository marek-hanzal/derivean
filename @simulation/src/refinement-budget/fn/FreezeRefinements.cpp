#include "refinement-budget/fn/FreezeRefinements.hpp"
#include "interval/fn/Intervals.hpp"
#include "interval/schema/LocalCoordinate.hpp"
#include "interval/schema/PositionIdentity.hpp"
#include "material-geometry/schema/SpaceBox.hpp"
#include "refinement-budget/schema/FrozenRefinement.hpp"
#include "refinement-budget/schema/LocatedRefinement.hpp"
#include "refinement-budget/schema/RefinementCandidate.hpp"
#include "refinement-evidence/fn/ValidActivitySource.hpp"
#include "refinement-request/fn/RefinementRegion.hpp"
#include "refinement-request/schema/AccuracyRequest.hpp"
#include "refinement-request/schema/AccuracyTolerance.hpp"
#include "refinement-request/schema/RefinementChange.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <map>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <tuple>
#include <utility>
#include <vector>

namespace derivean::simulation::refinement {
namespace {
auto budgetClass(const AccuracyTolerance& tolerance) {
    return std::tuple<std::string_view, std::string_view, std::string_view, double>{
        tolerance.observable, tolerance.unit, tolerance.budget, tolerance.maximumAbsoluteError};
}

bool validRequest(const AccuracyRequest& request) {
    const auto& tolerance = request.tolerance;
    const auto error = request.evidence.absoluteError;
    return !request.law.empty() && validRefinementRegion(request.region) && !tolerance.observable.empty() &&
           !tolerance.unit.empty() && !tolerance.budget.empty() && tolerance.maximumAbsoluteError >= 0 &&
           std::isfinite(tolerance.maximumAbsoluteError) && (!error || (*error >= 0 && std::isfinite(*error)));
}

std::expected<LocatedRefinement, std::string> locate(const AccuracyRequest& request, std::size_t original) {
    const auto start = interval::bindPosition(request.interval, {0, 1}).and_then(interval::positionIdentity);
    const auto end = interval::bindPosition(request.interval, {1, 1}).and_then(interval::positionIdentity);
    if (!start || !end) {
        return std::unexpected("refinement request requires a valid exact interval");
    }
    const auto& change = request.change;
    std::optional<interval::LocalCoordinate> cut;
    switch (change.axis) {
    case RefinementAxis::space:
        if (change.cut) {
            return std::unexpected("spatial refinement cannot specify a time cut");
        }
        break;
    case RefinementAxis::time:
        if (change.cut) {
            const auto position = interval::positionIdentity(*change.cut);
            if (!position || *position <= *start || *position >= *end ||
                position->rootIdentity != start->rootIdentity) {
                return std::unexpected("temporal refinement cut must lie strictly inside the request interval");
            }
            cut = position->coordinate;
            break;
        }
        return std::unexpected("temporal refinement requires a time cut");
    default:
        return std::unexpected("unknown refinement axis");
    }
    return LocatedRefinement{original, *start, end->coordinate, cut};
}

auto boxKey(world::SpaceBox box) {
    return std::array{box.lowerMeters.coordinateX, box.lowerMeters.coordinateY, box.lowerMeters.coordinateZ,
                      box.upperMeters.coordinateX, box.upperMeters.coordinateY, box.upperMeters.coordinateZ};
}

auto priority(const AccuracyRequest& request) {
    const auto error = request.evidence.absoluteError;
    // In one class the tolerance is fixed. This is equivalent to sorting by descending positive exceedance.
    const double rankedError = error ? std::max(*error, request.tolerance.maximumAbsoluteError) : 0;
    return std::tuple{!request.mandatory, request.tolerance.classRank, !error, -rankedError};
}

auto canonicalKey(const LocatedRefinement& location, const AccuracyRequest& request) {
    const auto& evidence = request.evidence;
    return std::tuple{boxKey(request.region.accuracy),
                      boxKey(request.region.reads),
                      std::string_view(request.law),
                      request.area,
                      location.start.rootIdentity,
                      location.start.coordinate,
                      location.end,
                      request.change.axis,
                      location.cut,
                      evidence.source,
                      evidence.absoluteError,
                      evidence.refinementAvailable,
                      std::string_view(evidence.reason)};
}

bool precedes(const LocatedRefinement& first, const LocatedRefinement& second,
              std::span<const RefinementCandidate> candidates) {
    const auto& firstRequest = candidates[first.original].request;
    const auto& secondRequest = candidates[second.original].request;
    const auto firstPriority = priority(firstRequest);
    const auto secondPriority = priority(secondRequest);
    return firstPriority != secondPriority ? firstPriority < secondPriority
                                           : canonicalKey(first, firstRequest) < canonicalKey(second, secondRequest);
}

std::expected<std::vector<LocatedRefinement>, std::string> locateInOrder(
    std::span<const RefinementCandidate> candidates) {
    using BudgetClass = decltype(budgetClass(std::declval<AccuracyTolerance>()));
    std::map<std::uint32_t, BudgetClass> classesByRank;
    std::map<BudgetClass, std::uint32_t> ranksByClass;
    std::vector<LocatedRefinement> order;
    order.reserve(candidates.size());
    for (std::size_t index = 0; index < candidates.size(); ++index) {
        const auto& candidate = candidates[index];
        const auto& request = candidate.request;
        if (!validRequest(request) || std::ranges::any_of(candidate.dependencies, [&](std::size_t dependency) {
                return dependency >= candidates.size();
            })) {
            return std::unexpected("invalid refinement request or dependency index");
        }
        if (!validActivitySource(request.evidence.source)) {
            return std::unexpected("invalid refinement evidence source");
        }
        if (request.evidence.reason.empty()) {
            return std::unexpected("refinement evidence requires a reason");
        }
        const auto rank = request.tolerance.classRank;
        const auto budget = budgetClass(request.tolerance);
        if (classesByRank.try_emplace(rank, budget).first->second != budget ||
            ranksByClass.try_emplace(budget, rank).first->second != rank) {
            return std::unexpected("refinement budget class and rank must identify each other");
        }
        const auto location = locate(request, index);
        if (!location) {
            return std::unexpected(location.error());
        }
        order.push_back(*location);
    }
    std::ranges::sort(order, [&](const LocatedRefinement& first, const LocatedRefinement& second) {
        return precedes(first, second, candidates);
    });
    return order;
}

} // namespace

std::expected<std::vector<FrozenRefinement>, std::string> freezeRefinements(
    std::span<const RefinementCandidate> candidates) {
    const auto order = locateInOrder(candidates);
    if (!order) {
        return std::unexpected(order.error());
    }
    std::vector<FrozenRefinement> frozen;
    std::vector<std::size_t> canonicalIndex(candidates.size());
    std::optional<LocatedRefinement> previous;
    for (const auto& location : *order) {
        if (!previous || precedes(*previous, location, candidates)) {
            frozen.push_back({location.original, {}});
            previous = location;
        } else {
            const auto cost = candidates[location.original].cost;
            const auto reference = candidates[previous->original].cost;
            if (cost.work != reference.work || cost.stateBytes != reference.stateBytes) {
                return std::unexpected("duplicate refinement requests have conflicting costs");
            }
        }
        canonicalIndex[location.original] = frozen.size() - 1;
    }
    for (std::size_t index = 0; index < candidates.size(); ++index) {
        auto& dependencies = frozen[canonicalIndex[index]].dependencies;
        for (const auto dependency : candidates[index].dependencies) {
            dependencies.push_back(canonicalIndex[dependency]);
        }
    }
    for (auto& entry : frozen) {
        std::ranges::sort(entry.dependencies);
        entry.dependencies.erase(std::ranges::unique(entry.dependencies).begin(), entry.dependencies.end());
    }
    return frozen;
}
} // namespace derivean::simulation::refinement
