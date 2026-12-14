#include "refinement-graph/fn/RefinementGraph.hpp"

#include "interval/fn/Intervals.hpp"
#include "interval/schema/Interval.hpp"
#include "interval/schema/IntervalPosition.hpp"
#include "refinement-flux/fn/ResolveRefinementFluxes.hpp"
#include "refinement-flux/schema/RefinementFlux.hpp"
#include "refinement-graph/schema/RefinementFluxBatch.hpp"
#include "refinement-graph/schema/RefinementSettlement.hpp"
#include "spatial-dependency/fn/ClosedSpatialRegion.hpp"
#include <algorithm>
#include <expected>
#include <memory>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace derivean::simulation::refinement {
namespace {
using ClippedInterval = std::expected<std::optional<interval::Interval>, std::string>;

ClippedInterval clipToInterval(const interval::Interval& source, const interval::Interval& current) {
    const auto first = interval::intervalBounds(source);
    const auto second = interval::intervalBounds(current);
    if (!first || !second || first->rootIdentity != second->rootIdentity) {
        return std::unexpected("flux proposal has an unrelated endpoint interval");
    }
    const interval::IntervalPosition sourceStart{source, {0, 1}};
    const interval::IntervalPosition sourceEnd{source, {1, 1}};
    const interval::IntervalPosition currentStart{current, {0, 1}};
    const interval::IntervalPosition currentEnd{current, {1, 1}};
    const auto sourceStartIdentity = interval::positionIdentity(sourceStart);
    const auto sourceEndIdentity = interval::positionIdentity(sourceEnd);
    const auto currentStartIdentity = interval::positionIdentity(currentStart);
    const auto currentEndIdentity = interval::positionIdentity(currentEnd);
    if (!sourceStartIdentity || !sourceEndIdentity || !currentStartIdentity || !currentEndIdentity) {
        return std::unexpected("flux proposal has an invalid endpoint interval");
    }
    if (*sourceStartIdentity >= *currentStartIdentity && *sourceEndIdentity <= *currentEndIdentity) {
        return source;
    }
    const auto& start = *sourceStartIdentity < *currentStartIdentity ? currentStart : sourceStart;
    const auto& end = *sourceEndIdentity < *currentEndIdentity ? sourceEnd : currentEnd;
    if (*sourceEndIdentity <= *currentStartIdentity || *currentEndIdentity <= *sourceStartIdentity) {
        return std::nullopt;
    }
    const auto localStart = interval::transferPosition(start, current);
    const auto localEnd = interval::transferPosition(end, current);
    if (!localStart || !localEnd) {
        return std::unexpected("flux proposal could not be clipped to the active interval");
    }
    const auto clipped = interval::subinterval(current, localStart->coordinate, localEnd->coordinate);
    if (!clipped) {
        return std::unexpected("flux endpoint lost precision at the active interval boundary");
    }
    return *clipped;
}

std::expected<std::vector<transfer::RefinementFlux>, std::string> clippedFluxes(const RefinementFluxBatch& batch,
                                                                                const interval::Interval& current) {
    std::vector<transfer::RefinementFlux> fluxes;
    fluxes.reserve(batch.fluxes.size());
    for (const auto& proposal : batch.fluxes) {
        const auto first = clipToInterval(proposal.firstInterval, current);
        const auto second = clipToInterval(proposal.secondInterval, current);
        if (!first || !second) {
            return std::unexpected(!first ? first.error() : second.error());
        }
        if (*first && *second) {
            auto& flux = fluxes.emplace_back(proposal);
            flux.firstInterval = **first;
            flux.secondInterval = **second;
        }
    }
    return fluxes;
}
} // namespace

FluxOutput proposeRefinementFluxes(const MatterInput& matter, const IntervalInput& frame,
                                   const ParametersInput& parameters) {
    if (!parameters.value->laws->flux) {
        return {std::make_shared<const RefinementFluxBatch>()};
    }
    auto batch = parameters.value->laws->flux(matter.value, frame.value);
    if (!batch) {
        return {std::unexpected(batch.error())};
    }
    const auto maximum = parameters.value->maximumFluxes;
    if (batch->fluxes.size() > maximum || batch->energyExchanges.size() > maximum - batch->fluxes.size() ||
        batch->reads.size() > maximum) {
        return {std::unexpected("sample refinement flux proposal limit exhausted")};
    }
    if (std::ranges::any_of(batch->reads, [](const auto& read) {
            return read.field.empty() || !validClosedSpatialRegion(read.region);
        })) {
        return {std::unexpected("invalid refinement flux read region")};
    }
    return {std::make_shared<const RefinementFluxBatch>(std::move(*batch))};
}

SettlementOutput settleRefinementFluxes(const MatterInput& matter, const IntervalInput& frame,
                                        const ParametersInput& parameters, const PlanOutput& plan,
                                        const FluxOutput& proposed) {
    if (!plan.value || (*plan.value)->source != matter.value || !(*plan.value)->selection.selected.empty()) {
        return {std::unexpected("flux settlement requires a current plan with no pending repairs")};
    }
    if (!proposed.value) {
        return {std::unexpected(proposed.value.error())};
    }
    const auto& batch = **proposed.value;
    const auto fluxes = clippedFluxes(batch, frame.value.interval);
    if (!fluxes) {
        return {std::unexpected(fluxes.error())};
    }
    auto replacements =
        transfer::resolveRefinementFluxes(matter.value, parameters.value->root, parameters.value->physical, *fluxes,
                                          batch.energyExchanges, frame.value.interval);
    if (!replacements) {
        return {std::unexpected(replacements.error())};
    }
    return {std::make_shared<const RefinementSettlement>(RefinementSettlement{matter.value, std::move(*replacements)})};
}
} // namespace derivean::simulation::refinement
