#include "refinement-execution/schema/RefinementBindings.hpp"

#include "calculation-execution/schema/ExecutionCounts.hpp"
#include "refinement-execution/fn/RetainedMatterBytes.hpp"
#include "refinement-execution/schema/RefinementDeferral.hpp"
#include "refinement-graph/schema/RefinementPlan.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <cstddef>
#include <expected>
#include <string>

namespace derivean::engine::refinement {
std::expected<void, std::string> RefinementBindings::rememberDeferrals(const physical::RefinementPlan& plan,
                                                                       const world::MatterView& base,
                                                                       execution::ExecutionCounts& counts) {
    const auto materialBytes = retainedMatterBytes({base.get(), plan.source.get()});
    const auto& selection = plan.selection;
    for (std::size_t offset = 0; offset < selection.deferred.size(); ++offset) {
        const auto& request = plan.candidates[selection.deferred[offset]].request;
        const auto& reason = selection.deferredReasons[offset];
        const auto bytes = sizeof(RefinementDeferral) + request.law.size() + request.tolerance.observable.size() +
                           request.tolerance.unit.size() + request.tolerance.budget.size() +
                           request.evidence.reason.size() + reason.size();
        const auto retained = materialBytes + deferralBytes;
        if (retained > limits.budget.stateBytes || bytes > limits.budget.stateBytes - retained) {
            return std::unexpected("refinement deferrals exceed the sample refinement state limit");
        }
        deferred.push_back({request, reason});
        deferralBytes += bytes;
        ++counts.deferredRefinements;
        recordFootprint(materialBytes, counts);
    }
    return {};
}
} // namespace derivean::engine::refinement
