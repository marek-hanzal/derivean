#include "AdaptiveExecution.hpp"
#include "AdaptiveMatter.hpp"

#include "material-geometry/schema/SpaceBox.hpp"
#include "refinement-budget/schema/RefinementCandidate.hpp"
#include "refinement-evidence/schema/ActivitySource.hpp"
#include "refinement-execution/schema/RefinementDeferral.hpp"
#include "refinement-execution/schema/RefinementLimits.hpp"
#include "spatial-accuracy/SpatialReadingFixtures.hpp"
#include "work-queue/service/WorkQueue.hpp"
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <format>
#include <optional>
#include <string>
#include <vector>

namespace derivean::engine::test::spatialAccuracy::adaptive {
void checkAdmissionBudget(const Store::Sample& initial, WorkQueue& queue) {
    using fixtures::require;
    engine::refinement::RefinementLimits limits;
    limits.budget.work = initial.matter->fields->extents.size() + initial.matter->entries.size();
    Store baseline(initial);
    auto publication = beginLaneStep(baseline, {}, 1, limits);
    require(advance(publication, queue) == execution::ExecutionStatus::committed &&
                publication.counts.refinementWork == limits.budget.work,
            "bare publication did not consume the exact work budget");
    const auto reference = baseline.read();

    const auto replay = [&](std::size_t count, bool reverse, std::uint64_t requestedWork) {
        const auto proposals = [&](const auto& matter, const auto& context) {
            std::vector<refinement::RefinementCandidate> requests;
            for (std::size_t index = 0; index < count; ++index) {
                const auto reads = matter->layout.coverage;
                auto accuracy = reads;
                accuracy.lowerMeters.coordinateZ = 0.5 + static_cast<double>(index) / 16;
                requests.push_back(
                    {{std::format("unfunded {}", index),
                      context.area,
                      context.interval,
                      {accuracy, reads},
                      {"owner volume", "m³", "optional support", 0, 0.1},
                      {refinement::ActivitySource::internalEvolution, 1, true, "prescribed optional activity"},
                      {refinement::RefinementAxis::space, std::nullopt},
                      false},
                     {requestedWork, 0},
                     {}});
            }
            if (reverse) {
                std::ranges::reverse(requests);
            }
            return requests;
        };
        Store store(initial);
        auto attempt = beginLaneStep(store, {proposals, {}}, 1, limits);
        const auto result = execution::executeSample(attempt, queue);
        require(result == execution::ExecutionStatus::committed &&
                    attempt.counts.refinementWork == publication.counts.refinementWork &&
                    attempt.counts.evaluations == publication.counts.evaluations &&
                    attempt.counts.spatialRepairs == 0 && attempt.counts.deferredRefinements == count &&
                    attempt.bindings.deferred.size() == count,
                std::format("{} optional requests at {} work each under cap {} yielded '{}', used {} work, deferred {}",
                            count, requestedWork, limits.budget.work, result ? "commit" : result.error().reason,
                            attempt.counts.refinementWork, attempt.bindings.deferred.size()));
        const auto committed = store.read();
        compareMatterBits(committed->matter, reference->matter);
        require(committed->time == reference->time &&
                    committed->time.elapsedSeconds == initial.time.elapsedSeconds + 1 &&
                    committed->continuation == reference->continuation,
                "optional deferrals changed the physical clock or continuation");

        std::vector<std::string> deferred;
        for (const auto& item : attempt.bindings.deferred) {
            require(!item.request.mandatory && item.request.evidence.refinementAvailable && !item.reason.empty(),
                    "valid optional request did not receive an explicit deferral");
            deferred.push_back(item.request.law);
        }
        auto unique = deferred;
        std::ranges::sort(unique);
        for (std::size_t index = 0; index < count; ++index) {
            require(unique[index] == std::format("unfunded {}", index), "deferral lost an optional request identity");
        }
        return deferred;
    };
    const auto tooMuchWork = limits.budget.work + 1;
    (void)replay(1, false, tooMuchWork);
    (void)replay(1, false, 1);
    const auto forward = replay(9, false, tooMuchWork);
    const auto backward = replay(9, true, tooMuchWork);
    require(forward == backward, "optional deferral order changed with request submission order");
}
} // namespace derivean::engine::test::spatialAccuracy::adaptive
