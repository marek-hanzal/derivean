#include "refinement-graph/fn/RefinementGraph.hpp"

#include "calculation-graph/schema/CalculationDecision.hpp"
#include "interval/fn/Intervals.hpp"
#include "interval/schema/IntervalPosition.hpp"
#include "refinement-budget/fn/SelectRefinements.hpp"
#include "refinement-budget/schema/RefinementCandidate.hpp"
#include "refinement-budget/schema/RefinementGroupInspection.hpp"
#include "refinement-graph/fn/InspectRefinementOwners.hpp"
#include "refinement-graph/fn/MatterCopyWork.hpp"
#include "refinement-graph/schema/RefinementOwnerSearch.hpp"
#include "refinement-graph/schema/RefinementPlan.hpp"
#include "refinement-request/schema/RefinementChange.hpp"
#include <algorithm>
#include <expected>
#include <memory>
#include <optional>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace derivean::simulation::refinement {
namespace {
using Planned = decltype(PlanOutput::value);

Planned select(const MatterInput& matter, const IntervalInput& frame, const ParametersInput& parameters) {
    const auto frameStart = interval::positionIdentity({frame.value.interval, {0, 1}});
    const auto frameEnd = interval::positionIdentity({frame.value.interval, {1, 1}});
    if (!frameStart || !frameEnd) {
        return std::unexpected("invalid active refinement interval");
    }
    std::vector<RefinementCandidate> candidates;
    if (parameters.value->laws->requests) {
        auto supplied = parameters.value->laws->requests(matter.value, frame.value);
        if (!supplied) {
            return std::unexpected(supplied.error());
        }
        candidates = std::move(*supplied);
    }
    if (candidates.size() > parameters.value->maximumRequests) {
        return std::unexpected("sample refinement request limit exhausted");
    }
    std::vector<RefinementOwners> owners(candidates.size());
    std::vector<std::optional<interval::IntervalPosition>> futureStarts;
    futureStarts.reserve(candidates.size());
    for (const auto& candidate : candidates) {
        auto& futureStart = futureStarts.emplace_back();
        const auto& request = candidate.request;
        const interval::IntervalPosition requestStart{request.interval, {0, 1}};
        const auto start = interval::positionIdentity(requestStart);
        const auto end = interval::positionIdentity({request.interval, {1, 1}});
        if (!start || !end || start->rootIdentity != frameStart->rootIdentity || *start < *frameStart ||
            *end > *frameEnd) {
            return std::unexpected("refinement request interval is outside the active interval");
        }
        if (*start != *frameStart) {
            futureStart = requestStart;
        }
    }
    auto remaining = parameters.value->remaining;
    // S03 also needs to copy the accepted inventory and its index when it publishes the sample.
    const auto copyWork = matterCopyWork(*matter.value);
    remaining.work -= std::min(remaining.work, copyWork);
    RefinementOwnerSearch search{matter.value, candidates, futureStarts, owners};
    bool cutAdmitted = false;
    auto selection = selectRefinements(
        candidates, remaining,
        [&](auto group, auto availableTests) -> std::expected<RefinementGroupInspection, std::string> {
            if (!parameters.value->laws->flux) {
                return inspectRefinementOwners(search, group, availableTests);
            }
            const bool mayCut = std::ranges::any_of(group, [&](auto index) {
                return candidates[index].request.change.axis == RefinementAxis::time || futureStarts[index].has_value();
            });
            const bool optionalGroup = std::ranges::none_of(group, [&](auto index) {
                return candidates[index].request.mandatory;
            });
            if (optionalGroup && copyWork != 0) {
                const auto projections = parameters.value->pendingIntervals + 1 + (cutAdmitted || mayCut);
                if (projections > availableTests / copyWork) {
                    return RefinementGroupInspection{0, "work reserved for flux projection"};
                }
                availableTests -= projections * copyWork;
            }
            auto inspection = inspectRefinementOwners(search, group, availableTests);
            if (inspection && !inspection->deferralReason) {
                cutAdmitted |= mayCut;
            }
            return inspection;
        });
    if (!selection) {
        return std::unexpected(selection.error());
    }
    const auto candidateTests = selection->inspectionWork;
    return std::make_shared<const RefinementPlan>(RefinementPlan{matter.value, std::move(candidates),
                                                                 std::move(*selection), std::move(owners),
                                                                 std::move(futureStarts), candidateTests});
}

graph::CalculationDecision selectCut(const RefinementPlan& plan) {
    using Action = graph::CalculationAction;
    const auto& selected = plan.selection.selected;
    if (selected.empty()) {
        return {};
    }
    const auto first = selected.front();
    if (plan.candidates[first].request.change.axis == RefinementAxis::space && !plan.futureStarts[first]) {
        return {};
    }
    std::optional<interval::IntervalPosition> earliest;
    for (const auto index : selected) {
        const auto& change = plan.candidates[index].request.change;
        if (change.axis == RefinementAxis::space && !plan.futureStarts[index]) {
            continue;
        }
        const auto& boundary = change.axis == RefinementAxis::time ? *change.cut : *plan.futureStarts[index];
        if (!earliest || *interval::positionIdentity(boundary) < *interval::positionIdentity(*earliest)) {
            earliest = boundary;
        }
    }
    return {Action::split, earliest};
}
} // namespace

std::tuple<PlanOutput, TimeDecision> planRefinement(const MatterInput& matter, const IntervalInput& frame,
                                                    const ParametersInput& parameters) {
    auto planned = select(matter, frame, parameters);
    auto decision = planned ? selectCut(**planned)
                            : graph::CalculationDecision{graph::CalculationAction::reject, {}, planned.error()};
    return {PlanOutput{std::move(planned)}, TimeDecision{std::move(decision)}};
}
} // namespace derivean::simulation::refinement
