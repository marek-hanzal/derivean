#include "refinement-graph/fn/RefinementGraph.hpp"

#include "calculation-graph/schema/CalculationDecision.hpp"
#include "interval/fn/Intervals.hpp"
#include "interval/schema/IntervalPosition.hpp"
#include "interval/schema/PositionIdentity.hpp"
#include "refinement-budget/fn/SelectRefinements.hpp"
#include "refinement-budget/schema/RefinementCandidate.hpp"
#include "refinement-budget/schema/RefinementGroupInspection.hpp"
#include "refinement-graph/fn/InspectRefinementOwners.hpp"
#include "refinement-graph/fn/MatterCopyWork.hpp"
#include "refinement-graph/schema/RefinementOwnerSearch.hpp"
#include "refinement-graph/schema/RefinementPlan.hpp"
#include "refinement-request/schema/RefinementChange.hpp"
#include <algorithm>
#include <cstdint>
#include <expected>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace derivean::simulation::refinement {
namespace {
using Planned = decltype(PlanOutput::value);

std::optional<interval::IntervalPosition> requestedCut(const RefinementChange& change,
                                                       const std::optional<interval::IntervalPosition>& futureStart) {
    return change.axis == RefinementAxis::time ? change.cut : futureStart;
}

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
    // A positive declaration covers one S03 cut at that boundary, even when several laws name it.
    std::map<interval::PositionIdentity, bool> admittedCuts;
    for (const auto& boundary : parameters.value->pendingCutBoundaries) {
        if (*frameStart < boundary) {
            admittedCuts.emplace(boundary, false);
        }
    }
    std::uint64_t admittedCutWork = admittedCuts.size();
    auto selection = selectRefinements(
        candidates, remaining,
        [&](auto group, auto availableTests) -> std::expected<RefinementGroupInspection, std::string> {
            std::map<interval::PositionIdentity, bool> groupCuts;
            bool declaredWork = false;
            bool optionalGroup = true;
            for (const auto index : group) {
                const auto& candidate = candidates[index];
                const bool coversCut = candidate.cost.work != 0;
                declaredWork |= coversCut;
                optionalGroup &= !candidate.request.mandatory;
                if (const auto boundary = requestedCut(candidate.request.change, futureStarts[index])) {
                    groupCuts[*interval::positionIdentity(*boundary)] |= coversCut;
                }
            }

            auto projections = parameters.value->pendingIntervals + admittedCuts.size() + 1;
            auto cutWork = admittedCutWork;
            std::uint64_t groupCutWork = 0;
            for (const auto& [boundary, funded] : groupCuts) {
                groupCutWork += !funded;
                const auto previous = admittedCuts.find(boundary);
                if (previous == admittedCuts.end()) {
                    ++projections;
                    cutWork += !funded;
                } else if (funded && !previous->second) {
                    --cutWork;
                }
            }
            const auto reservedWork = (optionalGroup ? cutWork : groupCutWork) + (groupCuts.empty() && !declaredWork);
            if (reservedWork > availableTests) {
                return RefinementGroupInspection{0, reservedWork == 1 && !declaredWork
                                                        ? "the refinement change needs at least one unit of work"
                                                        : "work reserved for refinement changes"};
            }
            availableTests -= reservedWork;
            if (optionalGroup && parameters.value->laws->flux && copyWork != 0) {
                if (projections > availableTests / copyWork) {
                    return RefinementGroupInspection{0, "work reserved for flux projection"};
                }
                availableTests -= projections * copyWork;
            }
            auto inspection = inspectRefinementOwners(search, group, availableTests);
            if (inspection && !inspection->deferralReason) {
                for (const auto& [boundary, funded] : groupCuts) {
                    admittedCuts[boundary] |= funded;
                }
                admittedCutWork = cutWork;
            }
            return inspection;
        });
    if (!selection) {
        return std::unexpected(selection.error());
    }
    std::vector<interval::PositionIdentity> knownCutBoundaries;
    knownCutBoundaries.reserve(admittedCuts.size());
    for (const auto& cut : admittedCuts) {
        knownCutBoundaries.push_back(cut.first);
    }
    const auto candidateTests = selection->inspectionWork;
    return std::make_shared<const RefinementPlan>(
        RefinementPlan{matter.value, std::move(candidates), std::move(*selection), std::move(owners),
                       std::move(futureStarts), candidateTests, std::move(knownCutBoundaries)});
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
        const auto boundary = requestedCut(plan.candidates[index].request.change, plan.futureStarts[index]);
        if (boundary &&
            (!earliest || *interval::positionIdentity(*boundary) < *interval::positionIdentity(*earliest))) {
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
