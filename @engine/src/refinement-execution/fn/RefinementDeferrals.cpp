#include "refinement-execution/schema/RefinementBindings.hpp"

#include "calculation-execution/schema/ExecutionCounts.hpp"
#include "refinement-execution/fn/RetainedMatterBytes.hpp"
#include "refinement-execution/schema/RefinementDeferral.hpp"
#include "refinement-graph/schema/RefinementPlan.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <expected>
#include <string>

namespace derivean::engine::refinement {
std::expected<void, std::string> RefinementBindings::rememberDeferrals(const physical::RefinementPlan& plan,
                                                                       const world::MatterView& base,
                                                                       execution::ExecutionCounts& counts) {
    auto deferralTextBytes = deferralBytes - deferred.capacity() * sizeof(RefinementDeferral);
    for (const auto index : plan.selection.deferred) {
        const auto& request = plan.candidates[index].request;
        const std::string reason = request.evidence.refinementAvailable
                                       ? "work or state budget or an unavailable dependency"
                                       : "no physical input for refinement";
        deferralTextBytes += request.law.size() + request.tolerance.observable.size() + request.tolerance.unit.size() +
                             request.tolerance.budget.size() + request.evidence.reason.size() + reason.size();
        deferred.push_back({request, reason});
        deferralBytes = deferred.capacity() * sizeof(RefinementDeferral) + deferralTextBytes;
        if (!recordFootprint(retainedMatterBytes({base.get(), plan.source.get()}), counts)) {
            return std::unexpected("refinement deferrals exceed the sample refinement state limit");
        }
    }
    counts.deferredRefinements += plan.selection.deferred.size();
    return {};
}
} // namespace derivean::engine::refinement
