#include "refinement-execution/schema/RefinementBindings.hpp"

#include "calculation-execution/schema/ExecutionCounts.hpp"
#include "refinement-execution/schema/RefinementDeferral.hpp"
#include "refinement-graph/schema/RefinementPlan.hpp"
#include <cstdint>
#include <expected>
#include <string>

namespace derivean::engine::refinement {
std::expected<void, std::string> RefinementBindings::rememberDeferrals(const physical::RefinementPlan& plan,
                                                                       execution::ExecutionCounts& counts) {
    for (const auto index : plan.selection.deferred) {
        const auto& request = plan.candidates[index].request;
        const std::string reason = request.evidence.refinementAvailable
                                       ? "work or state budget or an unavailable dependency"
                                       : "no physical input for refinement";
        const std::uint64_t bytes = sizeof(RefinementDeferral) + request.law.size() +
                                    request.tolerance.observable.size() + request.tolerance.unit.size() +
                                    request.tolerance.budget.size() + request.evidence.reason.size() + reason.size();
        if (bytes > limits.budget.stateBytes - deferralBytes) {
            return std::unexpected("refinement deferrals exceed the sample refinement state limit");
        }
        deferralBytes += bytes;
        deferred.push_back({request, reason});
    }
    counts.deferredRefinements += plan.selection.deferred.size();
    return {};
}
} // namespace derivean::engine::refinement
