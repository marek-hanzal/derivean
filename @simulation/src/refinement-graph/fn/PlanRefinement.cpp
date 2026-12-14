#include "refinement-graph/fn/RefinementGraph.hpp"

#include "calculation-graph/schema/CalculationContext.hpp"
#include "calculation-graph/schema/CalculationDecision.hpp"
#include "interval/fn/Intervals.hpp"
#include "interval/schema/IntervalPosition.hpp"
#include "material-geometry/schema/SpaceBox.hpp"
#include "refinement-budget/fn/SelectRefinements.hpp"
#include "refinement-budget/schema/RefinementCandidate.hpp"
#include "refinement-graph/fn/FindRefinementOwners.hpp"
#include "refinement-graph/schema/RefinementPlan.hpp"
#include "refinement-request/fn/RefinementRegion.hpp"
#include "refinement-request/schema/RefinementChange.hpp"
#include <array>
#include <cstdint>
#include <expected>
#include <map>
#include <memory>
#include <optional>
#include <tuple>
#include <utility>
#include <vector>

namespace derivean::simulation::refinement {
namespace {
using Planned = decltype(PlanOutput::value);

auto supportKey(world::SpaceBox region) {
    return std::array{region.lowerMeters.coordinateX, region.lowerMeters.coordinateY, region.lowerMeters.coordinateZ,
                      region.upperMeters.coordinateX, region.upperMeters.coordinateY, region.upperMeters.coordinateZ};
}

Planned select(const MatterInput& matter, const IntervalInput& frame, const ParametersInput& parameters) {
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
    auto remaining = parameters.value->remaining;
    using Owners = std::shared_ptr<const std::vector<std::uint32_t>>;
    std::vector<Owners> owners;
    owners.reserve(candidates.size());
    std::map<std::array<double, 6>, Owners> ownersBySupport;
    for (auto& candidate : candidates) {
        auto& selectedOwners = owners.emplace_back();
        const auto start = interval::bindPosition(candidate.request.interval, {0, 1});
        const auto end = interval::bindPosition(candidate.request.interval, {1, 1});
        if (!start || !end || !interval::transferPosition(*start, frame.value.interval) ||
            !interval::transferPosition(*end, frame.value.interval)) {
            return std::unexpected("refinement request interval is outside the active interval");
        }
        const auto& request = candidate.request;
        if (!validRefinementRegion(request.region)) {
            return std::unexpected("invalid refinement accuracy or read region");
        }
        if (request.change.axis != RefinementAxis::space || !request.evidence.refinementAvailable) {
            continue;
        }
        auto found = ownersBySupport.try_emplace(supportKey(request.region.accuracy));
        if (found.second) {
            auto affected = findRefinementOwners(matter.value, request.region.accuracy, remaining.work);
            if (!affected) {
                return std::unexpected(affected.error());
            }
            found.first->second = std::make_shared<const std::vector<std::uint32_t>>(std::move(*affected));
        }
        selectedOwners = found.first->second;
        if (selectedOwners->empty()) {
            candidate.request.evidence.refinementAvailable = false;
            candidate.request.evidence.reason += " (the accuracy region contains no refinable matter)";
        }
    }
    auto selection = selectRefinements(candidates, remaining);
    if (!selection) {
        return std::unexpected(selection.error());
    }
    return std::make_shared<const RefinementPlan>(RefinementPlan{matter.value, std::move(candidates),
                                                                 std::move(*selection), std::move(owners),
                                                                 parameters.value->remaining.work - remaining.work});
}

graph::CalculationDecision selectCut(const RefinementPlan& plan, const graph::CalculationContext& frame) {
    using Action = graph::CalculationAction;
    const auto& selected = plan.selection.selected;
    if (selected.empty() || plan.candidates[selected.front()].request.change.axis == RefinementAxis::space) {
        return {};
    }
    std::optional<interval::IntervalPosition> earliest;
    for (const auto index : selected) {
        const auto& change = plan.candidates[index].request.change;
        if (change.axis != RefinementAxis::time) {
            continue;
        }
        if (!change.cut) {
            return {Action::reject, {}, "time refinement requires a cut"};
        }
        const auto local = interval::transferPosition(*change.cut, frame.interval);
        if (!local || local->coordinate == interval::LocalCoordinate{0, 1} ||
            local->coordinate == interval::LocalCoordinate{1, 1}) {
            return {Action::reject, {}, "time refinement cut is outside the interval interior"};
        }
        if (!earliest || local->coordinate < earliest->coordinate) {
            earliest = *local;
        }
    }
    return {Action::split, earliest};
}
} // namespace

std::tuple<PlanOutput, TimeDecision> planRefinement(const MatterInput& matter, const IntervalInput& frame,
                                                    const ParametersInput& parameters) {
    auto planned = select(matter, frame, parameters);
    auto decision = planned ? selectCut(**planned, frame.value)
                            : graph::CalculationDecision{graph::CalculationAction::reject, {}, planned.error()};
    return {PlanOutput{std::move(planned)}, TimeDecision{std::move(decision)}};
}
} // namespace derivean::simulation::refinement
