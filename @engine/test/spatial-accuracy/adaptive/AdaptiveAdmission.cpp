#include "AdaptiveExecution.hpp"
#include "AdaptiveMatter.hpp"

#include "calculation-execution/schema/ExecutionFailure.hpp"
#include "calculation-graph/schema/CalculationContext.hpp"
#include "interval/fn/Intervals.hpp"
#include "material-geometry/schema/SpaceBox.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "refinement-budget/schema/RefinementCandidate.hpp"
#include "refinement-evidence/schema/ActivitySource.hpp"
#include "refinement-execution/schema/RefinementDeferral.hpp"
#include "refinement-execution/schema/RefinementLimits.hpp"
#include "refinement-graph/schema/RefinementFluxBatch.hpp"
#include "refinement-graph/schema/RefinementInputs.hpp"
#include "refinement-request/schema/RefinementChange.hpp"
#include "spatial-accuracy/SpatialReadingFixtures.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include "work-queue/service/WorkQueue.hpp"
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <format>
#include <initializer_list>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace derivean::engine::test::spatialAccuracy::adaptive {
namespace {
namespace interval = simulation::interval;
using fixtures::checked;
using fixtures::compare;
using fixtures::require;

constexpr world::SpaceBox vacuum{{0.85, 0.85, 0.75}, {0.9, 0.9, 0.875}};

refinement::RefinementFluxBatch contactHeatFlux(const world::MatterView&,
                                                const simulation::graph::CalculationContext& context) {
    return {{{0, 1, context.interval, context.interval, {}, 2}}, {}};
}

void verifyAdmission(const Store::Sample& initial, WorkQueue& queue, const refinement::RefinementFluxLaw& flux,
                     std::optional<world::SpaceBox> fixedAccuracy = std::nullopt, std::uint64_t knownCuts = 0,
                     std::uint64_t cutEstimate = 1) {
    const auto seconds = knownCuts + 1;
    const auto publicationWork = initial.matter->fields->extents.size() + initial.matter->entries.size();
    engine::refinement::RefinementLimits limits;
    limits.budget.work = publicationWork + (flux ? seconds * publicationWork : 0) + knownCuts;
    const auto root = interval::rootInterval(initial.matter->fields->revision);
    const auto mandatory = [&](const auto& matter, const auto& context) {
        std::vector<refinement::RefinementCandidate> requests;
        const auto whole = matter->layout.coverage;
        for (std::uint64_t boundary = 1; boundary <= knownCuts; ++boundary) {
            const auto cut = interval::bindPosition(root, {boundary, seconds}).value();
            const auto local = interval::transferPosition(cut, context.interval);
            if (local && local->coordinate != interval::LocalCoordinate{0, 1} &&
                local->coordinate != interval::LocalCoordinate{1, 1}) {
                requests.push_back({{"known cut",
                                     context.area,
                                     context.interval,
                                     {whole, whole},
                                     {"interval duration", "s", "known cuts", 0, 1},
                                     {refinement::ActivitySource::internalEvolution, static_cast<double>(seconds), true,
                                      "prescribed substep boundary"},
                                     {refinement::RefinementAxis::time, cut},
                                     true},
                                    {cutEstimate, 0},
                                    {}});
                if (cutEstimate == 0 && !interval::intervalBounds(context.interval).value().parent) {
                    auto coincident = requests.back();
                    coincident.request.law = "coincident cut from another law";
                    requests.push_back(std::move(coincident));
                }
            }
        }
        return requests;
    };
    Store baseline(initial);
    auto publication = beginLaneStep(baseline, {mandatory, flux}, seconds, limits);
    require(advance(publication, queue) == execution::ExecutionStatus::committed &&
                publication.counts.refinementWork == limits.budget.work &&
                publication.counts.subdivisions == knownCuts && publication.counts.acceptedIntervals == seconds,
            "mandatory control did not consume the exact work budget");
    const auto reference = baseline.read();

    const auto replay = [&](std::size_t count, bool reverse, std::uint64_t requestedWork, bool inFirstSubstep = false) {
        const auto proposals = [&](const auto& matter, const auto& context) {
            auto requests = mandatory(matter, context);
            const bool child = interval::intervalBounds(context.interval).value().parent != nullptr;
            const auto& physical = context.physicalInterval;
            const bool firstSubstep =
                child && physical.beginSeconds == initial.time.elapsedSeconds && physical.durationSeconds == 1;
            if (inFirstSubstep ? !firstSubstep : child) {
                return requests;
            }
            for (std::size_t index = 0; index < count; ++index) {
                const auto reads = matter->layout.coverage;
                auto accuracy = fixedAccuracy.value_or(reads);
                if (!fixedAccuracy) {
                    accuracy.lowerMeters.coordinateZ = 0.5 + static_cast<double>(index) / 16;
                }
                requests.push_back(
                    {{std::format("unfunded {}", index),
                      context.area,
                      context.interval,
                      {accuracy, reads},
                      {"owner volume", "m³", "optional support", 1, 0.1},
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
        auto attempt = beginLaneStep(store, {proposals, flux}, seconds, limits);
        const auto result = execution::executeSample(attempt, queue);
        const std::string_view outcome =
            result ? (*result == execution::ExecutionStatus::committed ? "committed" : "paused")
                   : std::string_view(result.error().reason);
        require(result == execution::ExecutionStatus::committed &&
                    attempt.counts.refinementWork == publication.counts.refinementWork &&
                    attempt.counts.evaluations == publication.counts.evaluations &&
                    attempt.counts.spatialRepairs == 0 && attempt.counts.subdivisions == knownCuts &&
                    attempt.counts.acceptedIntervals == seconds,
                std::format("{} optional requests at {} work each under cap {} yielded '{}', used {} work, deferred {}",
                            count, requestedWork, limits.budget.work, outcome, attempt.counts.refinementWork,
                            attempt.bindings.deferred.size()));
        const auto committed = store.read();
        compareMatterBits(committed->matter, reference->matter);
        require(committed->time == reference->time &&
                    committed->time.elapsedSeconds == initial.time.elapsedSeconds + seconds &&
                    committed->continuation == reference->continuation,
                "optional deferrals changed the physical clock or continuation");

        std::vector<std::string> deferred;
        // An optional request on a parent trial may leave no deferral after the trial has been split.
        if (knownCuts != 0 && !inFirstSubstep) {
            return deferred;
        }
        require(attempt.counts.deferredRefinements == count && attempt.bindings.deferred.size() == count,
                "optional deferral count did not match the requests");
        for (const auto& item : attempt.bindings.deferred) {
            require(!item.request.mandatory && item.request.evidence.refinementAvailable && !item.reason.empty(),
                    "valid optional request did not receive an explicit deferral");
            const bool deferredBeforeSearch = item.reason.contains("at least one unit of work") ||
                                              (flux && item.reason.contains("work reserved for flux projection"));
            require(requestedWork != 0 || deferredBeforeSearch,
                    std::format("zero-estimate request reached owner search instead of deferring at admission: {}",
                                item.reason));
            if (inFirstSubstep) {
                const auto begin = interval::positionIdentity({item.request.interval, {0, 1}}).value();
                const auto end = interval::positionIdentity({item.request.interval, {1, 1}}).value();
                require(begin.coordinate == interval::LocalCoordinate{0, 1} &&
                            end.coordinate == interval::LocalCoordinate{1, seconds} &&
                            item.reason.contains("work reserved for flux projection"),
                        "the first substep did not defer its request against the pending flux work");
            }
            deferred.push_back(item.request.law);
        }
        auto unique = deferred;
        std::ranges::sort(unique);
        for (std::size_t index = 0; index < count; ++index) {
            require(unique[index] == std::format("unfunded {}", index), "deferral lost an optional request identity");
        }
        return deferred;
    };
    if (flux) {
        // A 1/2 m² contact at 2 W/m² transfers one joule per second.
        const auto joules = static_cast<double>(seconds);
        compare(reference->matter->fields->internalEnergyJoules.at(0), 100 - joules, 0, "mandatory flux donor in J");
        compare(reference->matter->fields->internalEnergyJoules.at(1), 100 + joules, 0,
                "mandatory flux recipient in J");
        if (cutEstimate != 0) {
            (void)replay(1, false, 1);
        }
        if (knownCuts == 0) {
            (void)replay(1, false, 0);
        } else {
            (void)replay(1, false, 1, true);
            (void)replay(1, false, 0, true);
        }
        return;
    }
    const auto tooMuchWork = limits.budget.work + 1;
    (void)replay(1, false, tooMuchWork);
    (void)replay(1, false, 1);
    (void)replay(1, false, 0);
    for (const auto requestedWork : {tooMuchWork, std::uint64_t{1}}) {
        const auto forward = replay(9, false, requestedWork);
        const auto backward = replay(9, true, requestedWork);
        require(forward == backward, "optional deferral order changed with request submission order");
    }
}
} // namespace

void checkAdmissionBudget(const Store::Sample& initial, WorkQueue& queue) {
    require(world::closedCandidates(*initial.matter, vacuum).size() == 1,
            "vacuum control must have one broad candidate");
    const auto volume = checked(world::readAnalyticVolume(initial.matter, vacuum), "integrate the optional vacuum box");
    compare(volume.occupiedCubicMeters, 0, 0, "occupied volume in the optional vacuum box in m³");
    verifyAdmission(initial, queue, {});
    verifyAdmission(initial, queue, contactHeatFlux, vacuum);
    verifyAdmission(initial, queue, contactHeatFlux, vacuum, 2);
    verifyAdmission(initial, queue, contactHeatFlux, vacuum, 2, 0);
}
} // namespace derivean::engine::test::spatialAccuracy::adaptive
