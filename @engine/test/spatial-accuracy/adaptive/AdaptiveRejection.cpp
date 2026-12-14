#include "AdaptiveExecution.hpp"
#include "AdaptiveInputs.hpp"
#include "AdaptiveMatter.hpp"
#include "AdaptiveSignal.hpp"

#include "interval/fn/Intervals.hpp"
#include "refinement-budget/schema/RefinementCandidate.hpp"
#include "refinement-evidence/schema/ActivitySource.hpp"
#include "refinement-execution/schema/RefinementLimits.hpp"
#include "refinement-graph/schema/RefinementFluxBatch.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include "spatial-accuracy/SpatialReadingFixtures.hpp"
#include "work-queue/service/WorkQueue.hpp"
#include <cstddef>
#include <expected>
#include <format>
#include <string>
#include <string_view>
#include <vector>

namespace derivean::engine::test::spatialAccuracy::adaptive {
namespace {
using fixtures::require;

auto requireLaneRefinement(double stationMeters, bool known = true) {
    return [=](const auto& matter, const auto& context) {
        std::vector<refinement::RefinementCandidate> requested;
        if (const auto candidate =
                laneSpaceRequest(matter, context, stationMeters, refinement::ActivitySource::incomingTransfer, known)) {
            requested.push_back(*candidate);
        }
        return requested;
    };
}

void rejected(Store& store, const Store::View& base, auto& attempt, auto& queue, std::string_view reason = {}) {
    const auto result = execution::executeSample(attempt, queue);
    require(!result && result.error().reason.find(reason) != std::string::npos && store.read() == base &&
                !attempt.published,
            std::format("expected adaptive rejection containing '{}', got '{}'", reason,
                        result ? "success" : result.error().reason));
    require(!execution::executeSample(attempt, queue), "failed adaptive attempt resumed");
}

void checkRetry(const Store::Sample& initial) {
    Store store(initial);
    const auto base = store.read();
    WorkQueue queue;
    engine::refinement::RefinementLimits limits;
    limits.budget.work = 0;
    auto overBudget = beginLaneStep(store, {requireLaneRefinement(0), {}}, 1, limits);
    rejected(store, base, overBudget, queue, "mandatory refinement group exceeds the remaining work or state budget");

    engine::refinement::RefinementLimits evaluationLimit;
    evaluationLimit.maximumEvaluations = 2;
    auto stoppedAfterRepair = beginLaneStep(store, {requireLaneRefinement(0), {}}, 1, evaluationLimit);
    rejected(store, base, stoppedAfterRepair, queue, "evaluation limit");
    require(stoppedAfterRepair.counts.spatialRepairs != 0, "evaluation cap was not exercised after private work");

    auto unresolved = beginLaneStep(store, {requireLaneRefinement(0, false), {}}, 1);
    rejected(store, base, unresolved, queue, "no physical input");
    require(unresolved.counts.spatialRepairs == 0, "missing physical evidence triggered a fictitious repair");

    const auto failTransfer = [](const auto& matter,
                                 const auto&) -> std::expected<refinement::RefinementFluxBatch, std::string> {
        if (largestLaneOwnerCubicMeters(matter, laneRegion(0, 0.75).accuracy) > maximumOwnerCubicMeters) {
            return refinement::RefinementFluxBatch{};
        }
        return std::unexpected("prescribed late fixture failure");
    };
    auto failed = beginLaneStep(store, {requireLaneRefinement(0), failTransfer}, 1);
    rejected(store, base, failed, queue, "prescribed late fixture failure");
    require(failed.counts.spatialRepairs != 0, "fixture fault failed before any private refinement");

    auto retry = beginLaneStep(store, {requireLaneRefinement(0), acrossLaneContact}, 1);
    require(advance(retry, queue) == execution::ExecutionStatus::committed, "adaptive retry failed");
    Store reference(initial);
    auto clean = beginLaneStep(reference, {requireLaneRefinement(0), acrossLaneContact}, 1);
    require(advance(clean, queue) == execution::ExecutionStatus::committed, "clean adaptive reference failed");
    compareMatterBits(store.read()->matter, reference.read()->matter);
    require(store.read()->time == reference.read()->time &&
                store.read()->continuation == reference.read()->continuation,
            "adaptive retry changed the clock or continuation");
}

void checkRequestEquivalence(const Store::Sample& initial) {
    WorkQueue queue;
    Store baseline(initial);
    auto single = beginLaneStep(baseline, {requireLaneRefinement(0), {}}, 1);
    require(advance(single, queue) == execution::ExecutionStatus::committed && single.counts.refinementWork > 1 &&
                single.counts.peakCandidateBytes > 1,
            "single request did not establish the control budgets");

    Store replay(initial);
    const auto before = replay.read();
    engine::refinement::RefinementLimits limits;
    limits.budget.work = single.counts.refinementWork;
    limits.budget.stateBytes = single.counts.peakCandidateBytes;
    auto workLimit = limits;
    --workLimit.budget.work;
    auto shortOfWork = beginLaneStep(replay, {requireLaneRefinement(0), {}}, 1, workLimit);
    rejected(replay, before, shortOfWork, queue, "work limit");
    require(shortOfWork.counts.spatialRepairs > 0, "tight work limit did not roll back a private repair");

    auto stateLimit = limits;
    --stateLimit.budget.stateBytes;
    auto shortOfState = beginLaneStep(replay, {requireLaneRefinement(0), {}}, 1, stateLimit);
    rejected(replay, before, shortOfState, queue, "state limit");
    require(shortOfState.counts.spatialRepairs > 0, "tight state limit did not roll back a private repair");

    const auto duplicateRequests = [request = requireLaneRefinement(0)](const auto& matter, const auto& context) {
        const auto once = request(matter, context);
        return once.empty() ? once : std::vector(2, once.front());
    };
    auto duplicate = beginLaneStep(replay, {duplicateRequests, {}}, 1, limits);
    const auto repeated = execution::executeSample(duplicate, queue);
    require(repeated == execution::ExecutionStatus::committed &&
                duplicate.counts.refinementWork == single.counts.refinementWork &&
                duplicate.counts.refinedParents == single.counts.refinedParents,
            std::format("two equivalent requests used {} work with a budget of {} from the single request, result '{}'",
                        duplicate.counts.refinementWork, single.counts.refinementWork,
                        repeated ? "committed" : repeated.error().reason));
    compareMatterBits(replay.read()->matter, baseline.read()->matter);
    require(replay.read()->time == baseline.read()->time &&
                replay.read()->continuation == baseline.read()->continuation,
            "equivalent requests changed adaptive continuation");

    Store conflict(initial);
    const auto conflictingRequests = [&](const auto& matter, const auto& context) {
        auto twice = duplicateRequests(matter, context);
        if (!twice.empty()) {
            ++twice.back().cost.work;
        }
        return twice;
    };
    const auto base = conflict.read();
    auto conflicting = beginLaneStep(conflict, {conflictingRequests, {}}, 1);
    rejected(conflict, base, conflicting, queue, "cost");
}

void checkChildInterval(const Store::Sample& initial) {
    Store store(initial);
    WorkQueue queue;
    const auto base = store.read();
    const auto lease = store.begin(base);
    const auto prepared = clock::prepareDayTimeSample(base->time, 2).value();
    const auto root = simulation::interval::rootInterval(initial.matter->fields->revision);
    const auto child = simulation::interval::intervalPart(root, 0, 2).value();
    auto invalid = engine::refinement::beginRefinementSample(store, base, prepared, child, {{}, acrossLaneContact});
    rejected(store, base, invalid, queue, "full root interval");
    require(store.isActive(lease) && invalid.counts.evaluations == 0,
            "subinterval superseded a valid root attempt or started physical work");
}

template <class BeforeCollect> struct LateCompletion {
    WorkQueue workers{2};
    BeforeCollect beforeCollect;

    void runBatch(std::size_t count, auto&& evaluate) {
        workers.runBatch(count, evaluate);
        beforeCollect();
    }
};

void checkLate(const Store::Sample& initial) {
    Store store(initial);
    const auto base = store.read();
    auto old = beginLaneStep(store, {requireLaneRefinement(0), acrossLaneContact}, 1);
    Store::View replacement;
    const auto replace = [&] {
        if (!replacement && old.counts.spatialRepairs != 0) {
            WorkQueue currentQueue;
            auto current = beginLaneStep(store, {requireLaneRefinement(2), {}}, 1);
            require(advance(current, currentQueue) == execution::ExecutionStatus::committed,
                    "newer adaptive attempt could not publish");
            replacement = store.read();
        }
    };
    LateCompletion<decltype(replace)> delayed{WorkQueue{2}, replace};
    const auto result = execution::executeSample(old, delayed);
    require(!result && result.error().reason.contains("superseded") && replacement && replacement != base &&
                store.read() == replacement && !old.published &&
                countLaneOwners(replacement->matter, laneBox(0, 1)) == 6 &&
                countLaneOwners(replacement->matter, laneBox(2, 3)) == 12,
            "late adaptive work displaced the new partition");
}
} // namespace

void checkRejectionAndLateWork() {
    const auto initial = laneSample(makeLane());
    checkRetry(initial);
    checkChildInterval(initial);
    checkLate(initial);
}

void checkEquivalentRequests() {
    checkRequestEquivalence(laneSample(makeLane()));
}
} // namespace derivean::engine::test::spatialAccuracy::adaptive
