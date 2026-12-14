#include "ExecutionChecks.hpp"

#include "ExecutionFixture.hpp"
#include "ExecutionIsolation.hpp"
#include "ExecutionSelection.hpp"
#include "calculation-acceptance/CompletionOrder.hpp"
#include "interaction-execution/fn/MakeInteractionFluxLaw.hpp"
#include "interval/fn/Intervals.hpp"
#include "material-geometry/fn/RoundRational.hpp"
#include "refinement-evidence/schema/ActivitySource.hpp"
#include "refinement-execution/fn/BeginRefinementSample.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <exception>
#include <format>
#include <limits>
#include <span>

namespace derivean::engine::test::interaction {
namespace {
namespace clock = simulation::time;
namespace interval = simulation::interval;
namespace physics = simulation::refinement;
namespace planning = engine::interaction;
using namespace executionControl;

struct ReadObservation {
    world::MatterView source;
    interval::Interval frame;
    clock::PhysicalInterval physical;
};

clock::PreparedSample prepare(const Store::Sample& sample) {
    return sample.time.mode == clock::TimeMode::DeepTime
               ? checked(clock::prepareDeepTimeSample(sample.time), "prepare Deep Time")
               : checked(clock::prepareDayTimeSample(sample.time, 2), "prepare Day Time");
}

std::vector<physics::RefinementCandidate> splitRoot(const world::MatterView&,
                                                    const simulation::graph::CalculationContext& occurrence) {
    if (checked(interval::intervalBounds(occurrence.interval), "read the attempt interval").parent) {
        return {};
    }
    const auto cut = checked(interval::bindPosition(occurrence.interval, {1, 2}), "bind the midpoint");
    const auto durationSeconds = world::roundRationalToBinary64(occurrence.physicalInterval.durationSeconds);
    return {{{
                 "spatial interaction replay midpoint",
                 occurrence.area,
                 occurrence.interval,
                 {wholePair, wholePair},
                 {"interval duration", "s", "replay control", 0, durationSeconds / 2},
                 {physics::ActivitySource::internalEvolution, durationSeconds, true, "prescribed substep"},
                 {physics::RefinementAxis::time, cut},
                 true,
             },
             {1, 0},
             {}}};
}

auto prescribeEnergy(auto& neighborhoodQueue, const clock::PreparedSample& prepared, bool reverse,
                     std::vector<ReadObservation>& observations) {
    // The full face is 1 m². Transfer 2 J over the root duration at a uniform areal rate.
    const auto rate = world::roundRationalToBinary64(2 / prepared.physical.durationSeconds);
    return planning::makeInteractionFluxLaw(
        neighborhoodQueue, neighborhoodQueries.size(),
        [reverse](const world::MatterView&, const simulation::graph::CalculationContext&)
            -> std::expected<std::vector<simulation::InteractionNeighborhoodQuery>, std::string> {
            std::vector queries(neighborhoodQueries.begin(), neighborhoodQueries.end());
            if (reverse) {
                std::ranges::reverse(queries);
            }
            return queries;
        },
        [&observations, rate, reverse](const world::MatterView& source,
                                       const simulation::graph::CalculationContext& occurrence,
                                       std::span<const simulation::InteractionNeighborhood> neighborhoods)
            -> std::expected<physics::RefinementFluxBatch, std::string> {
            observations.push_back({source, occurrence.interval, occurrence.physicalInterval});
            require(neighborhoods.size() == 3,
                    std::format("expected three exact queries for five requests, got {}", neighborhoods.size()));
            physics::RefinementFluxBatch batch;
            for (const auto& neighborhood : neighborhoods) {
                require(neighborhood.matter == source && neighborhood.contacts.fields == source->fields,
                        "the planner returned contact traces from a different trial view");
                for (const auto& patch : neighborhood.contacts.patches) {
                    if (patch.oppositePoint) {
                        const auto signedRate = neighborhood.query.owner == 0 ? rate : -rate;
                        batch.fluxes.push_back(
                            energyFlux(neighborhood, *patch.oppositePoint, occurrence.interval, signedRate));
                    }
                }
            }
            require(batch.fluxes.size() == 3,
                    std::format("expected three representations of one contact, got {}", batch.fluxes.size()));
            if (reverse) {
                std::ranges::reverse(batch.fluxes);
            }
            batch.reads.push_back({occurrence.area, "energy contact traces", wholePair});
            return batch;
        });
}

void advance(Store& store, OrderedBatches& executiveQueue, OrderedBatches& neighborhoodQueue, bool reverse,
             bool pause) {
    const auto base = store.read();
    const auto prepared = prepare(*base);
    std::vector<ReadObservation> observations;
    auto attempt = engine::refinement::beginRefinementSample(
        store, base, prepared, interval::rootInterval(base->matter->fields->revision),
        {splitRoot, prescribeEnergy(neighborhoodQueue, prepared, reverse, observations)});
    unsigned pauses = 0;
    for (;;) {
        const auto result =
            execution::executeSample(attempt, executiveQueue, pause ? 1 : std::numeric_limits<std::size_t>::max());
        require(result.has_value(), result ? "" : result.error().reason);
        if (*result == execution::ExecutionStatus::committed) {
            break;
        }
        require(++pauses < 16 && store.read() == base, "a partial sample escaped S03 while the attempt paused");
    }
    require((!pause || pauses > 0) && store.read() == attempt.published && store.read()->time == prepared.after,
            "the replay clock and matter did not publish together");
    require(attempt.counts.subdivisions == 1 && attempt.counts.acceptedIntervals == 2 && observations.size() == 3,
            std::format("expected root and two half intervals, got {} cuts, {} acceptances, {} neighborhood passes",
                        attempt.counts.subdivisions, attempt.counts.acceptedIntervals, observations.size()));
    const auto& root = observations[0];
    const auto& left = observations[1];
    const auto& right = observations[2];
    require(root.source == base->matter && left.source == root.source && left.frame != root.frame &&
                right.frame != left.frame && right.source != left.source &&
                right.source->fields->revision == base->matter->fields->revision &&
                right.physical.beginSeconds == left.physical.beginSeconds + left.physical.durationSeconds &&
                left.physical.beginSeconds == root.physical.beginSeconds &&
                left.physical.durationSeconds == right.physical.durationSeconds &&
                left.physical.durationSeconds + right.physical.durationSeconds == root.physical.durationSeconds,
            "a substep used a stale neighborhood by matching the private revision or root clock");
    const auto startJoules = base->matter->fields->internalEnergyJoules.front();
    const auto midpointJoules = right.source->fields->internalEnergyJoules.front();
    const auto finishJoules = store.read()->matter->fields->internalEnergyJoules;
    require(midpointJoules == startJoules - 1 && finishJoules.front() == startJoules - 2 &&
                finishJoules.back() == base->matter->fields->internalEnergyJoules.back() + 2,
            std::format("one shared contact must convey 1 J per half, got withdrawal {:.17g} J then {:.17g} J",
                        startJoules - midpointJoules, startJoules - finishJoules.front()));
}

void checkReplay(clock::TimeMode mode) {
    auto initial = initialSample(mode);
    Store baseline{initial};
    Store parallel{initial};
    Store reordered{std::move(initial)};
    WorkQueue directExecutive;
    WorkQueue directNeighborhood;
    WorkQueue parallelExecutive{3};
    WorkQueue parallelNeighborhood{4};
    OrderedBatches forwardExecutive{directExecutive, CompletionOrder::forward};
    OrderedBatches forwardNeighborhood{directNeighborhood, CompletionOrder::forward};
    OrderedBatches unrestrictedExecutive{parallelExecutive, CompletionOrder::unrestricted};
    OrderedBatches unrestrictedNeighborhood{parallelNeighborhood, CompletionOrder::unrestricted};
    OrderedBatches reverseExecutive{parallelExecutive, CompletionOrder::reverse};
    OrderedBatches reverseNeighborhood{parallelNeighborhood, CompletionOrder::reverse};

    advance(baseline, forwardExecutive, forwardNeighborhood, false, false);
    advance(parallel, unrestrictedExecutive, unrestrictedNeighborhood, false, false);
    advance(reordered, reverseExecutive, reverseNeighborhood, true, true);
    const auto archive = archiveSample(*baseline.read());
    require(archive == archiveSample(*parallel.read()) && archive == archiveSample(*reordered.read()),
            "worker count, input order or pause changed the first committed sample bits");
    require(unrestrictedNeighborhood.largestBatch == 3 && reverseNeighborhood.largestBatch == 3 &&
                unrestrictedExecutive.largestBatch > 1,
            "the replay exercised neither parallel slots nor a reversed batch");

    auto restored = restoreSample(archive);
    require(restored.matter != baseline.read()->matter && restored.matter->fields != baseline.read()->matter->fields &&
                restored.matter->entries == baseline.read()->matter->entries && archive == archiveSample(restored),
            "v2 restoration did not build a fresh matter view with identical stored state and index");
    Store restarted{std::move(restored)};
    advance(baseline, forwardExecutive, forwardNeighborhood, false, false);
    advance(parallel, unrestrictedExecutive, unrestrictedNeighborhood, false, false);
    advance(reordered, reverseExecutive, reverseNeighborhood, true, true);
    advance(restarted, reverseExecutive, reverseNeighborhood, true, true);
    const auto continuation = archiveSample(*baseline.read());
    require(continuation == archiveSample(*parallel.read()) && continuation == archiveSample(*reordered.read()) &&
                continuation == archiveSample(*restarted.read()) &&
                baseline.read()->matter->entries == restarted.read()->matter->entries,
            "continuation after v2 restart, worker change, or paused replay changed the sample bits");
    std::printf("execution %s | 5 requests -> 3 reads per pass | 2 half-steps per sample | v2 continuation identical\n",
                mode == clock::TimeMode::DeepTime ? "Deep Time" : "Day Time");
}

void checkSupersededAttempt() {
    Store store{initialSample(clock::TimeMode::DayTime)};
    const auto base = store.read();
    const auto prepared = prepare(*base);
    std::vector<ReadObservation> observations;
    WorkQueue executive;
    WorkQueue neighborhood{2};
    auto attempt = engine::refinement::beginRefinementSample(
        store, base, prepared, interval::rootInterval(base->matter->fields->revision),
        {splitRoot, prescribeEnergy(neighborhood, prepared, false, observations)});
    require(execution::executeSample(attempt, executive, 2) == execution::ExecutionStatus::paused &&
                observations.size() == 1 && store.read() == base,
            "expected one completed neighborhood pass in a paused attempt");

    const auto archive = archiveSample(*base);
    store.replace(restoreSample(archive));
    const auto fresh = store.read();
    const auto stale = execution::executeSample(attempt, executive);
    require(!stale && stale.error().reason.contains("superseded") && !attempt.published && store.read() == fresh &&
                observations.size() == 1 && archiveSample(*fresh) == archive,
            "a superseded attempt published or resumed neighborhood work after equal-clock v2 replacement");

    auto nested = engine::refinement::beginRefinementSample(
        store, fresh, prepared, interval::rootInterval(fresh->matter->fields->revision),
        {splitRoot, prescribeEnergy(executive, prepared, false, observations)});
    const auto rejected = execution::executeSample(nested, executive);
    require(!rejected && rejected.error().reason.contains("active batch") && !nested.published && store.read() == fresh,
            "nested work on the same queue did not atomically reject the attempt");
    OrderedBatches retryExecutive{executive, CompletionOrder::forward};
    OrderedBatches retryNeighborhood{neighborhood, CompletionOrder::unrestricted};
    advance(store, retryExecutive, retryNeighborhood, false, false);
    std::puts(
        "execution rejection | paused work rejected after replacement | recursive queue rejected | retry committed");
}
} // namespace

bool checkExecution() try {
    const auto started = std::chrono::steady_clock::now();
    checkReplay(clock::TimeMode::DeepTime);
    checkReplay(clock::TimeMode::DayTime);
    checkSupersededAttempt();
    executionControl::checkContactSelection();
    executionControl::checkInteractionIsolation();
    const auto elapsed = std::chrono::duration<double, std::milli>{std::chrono::steady_clock::now() - started};
    std::printf("execution | %.3f ms for both clock modes, v2 roundtrips and rejection controls\n", elapsed.count());
    return true;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "spatial interaction execution | %s\n", failure.what());
    return false;
}
} // namespace derivean::engine::test::interaction
