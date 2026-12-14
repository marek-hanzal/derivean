#include "refinement-graph/fn/RefinementGraph.hpp"

#include "refinement-flux/fn/ResolveRefinementFluxes.hpp"
#include "refinement-graph/schema/RefinementFluxBatch.hpp"
#include "refinement-graph/schema/RefinementSettlement.hpp"
#include "spatial-dependency/fn/ClosedSpatialRegion.hpp"
#include <algorithm>
#include <expected>
#include <memory>
#include <utility>

namespace derivean::simulation::refinement {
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
    auto replacements =
        transfer::resolveRefinementFluxes(matter.value, parameters.value->root, parameters.value->physical,
                                          batch.fluxes, batch.energyExchanges, frame.value.interval);
    if (!replacements) {
        return {std::unexpected(replacements.error())};
    }
    return {std::make_shared<const RefinementSettlement>(RefinementSettlement{matter.value, std::move(*replacements)})};
}
} // namespace derivean::simulation::refinement
