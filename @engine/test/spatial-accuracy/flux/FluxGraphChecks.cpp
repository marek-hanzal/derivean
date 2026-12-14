#include "FluxGraphChecks.hpp"

#include "FluxFixture.hpp"
#include "FluxReference.hpp"
#include "calculation-execution/fn/ExecuteSample.hpp"
#include "calculation-execution/schema/ExecutionFailure.hpp"
#include "calculation-execution/service/SampleStore.hpp"
#include "calculation-graph/schema/CalculationContext.hpp"
#include "interval/fn/Intervals.hpp"
#include "material-geometry/schema/MaterialVolume.hpp"
#include "material-geometry/schema/SpaceBox.hpp"
#include "matter/schema/MaterialPointInput.hpp"
#include "refinement-budget/schema/RefinementCandidate.hpp"
#include "refinement-evidence/schema/ActivitySource.hpp"
#include "refinement-execution/fn/BeginRefinementSample.hpp"
#include "refinement-flux/schema/RefinementFlux.hpp"
#include "refinement-graph/fn/RefinementGraph.hpp"
#include "refinement-graph/schema/RefinementFluxBatch.hpp"
#include "refinement-graph/schema/RefinementInputs.hpp"
#include "refinement-request/schema/RefinementChange.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include "sample-time/schema/SampleTime.hpp"
#include "spatial-accuracy/SpatialReadingFixtures.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include "work-queue/service/WorkQueue.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <format>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace derivean::engine::test::spatialAccuracy::flux {
namespace {
using namespace fixtures;
namespace interval = simulation::interval;
namespace time = simulation::time;
namespace graph = simulation::graph;
namespace law = simulation::refinement;
using Store = execution::SampleStore<time::SampleTime, std::uint64_t>;

enum class FluxInput { ordered, reordered, duplicate };

law::RefinementInputs fluxInput(const world::MatterView& current, FluxInput variant) {
    return {.flux = [current, variant](const world::MatterView& view, const graph::CalculationContext& context)
                -> std::expected<law::RefinementFluxBatch, std::string> {
        if (view->fields != current->fields || context.physicalInterval.durationSeconds != 4) {
            return std::unexpected("flux did not receive the graph's four-second S09d source");
        }
        auto proposals = prescribedFluxes(context.interval, 1);
        if (variant == FluxInput::reordered) {
            std::ranges::reverse(proposals);
            for (auto& proposal : proposals) {
                reverseFluxRepresentation(proposal);
            }
        } else if (variant == FluxInput::duplicate) {
            auto duplicate = proposals.front();
            reverseFluxRepresentation(duplicate);
            proposals.push_back(std::move(duplicate));
        }
        return law::RefinementFluxBatch{std::move(proposals), {}};
    }};
}

Store::View executeFluxSample(const world::MatterView& view, bool retry, std::size_t participants) {
    const auto boundary = time::deepTimeBoundary(1, 1);
    require(boundary.has_value(), "construct the final Deep Time boundary");
    const auto clock = time::enterDayTime(*boundary);
    require(clock.has_value(), "enter Day Time for a four-second physical sample");
    const auto prepared = time::prepareDayTimeSample(*clock, 4);
    require(prepared.has_value(), "prepare the exact four-second Day Time step");
    Store store({view, *clock, 17});
    const auto base = store.read();
    const auto root = interval::rootInterval(559);
    WorkQueue queue(participants);
    if (retry) {
        auto rejected =
            refinement::beginRefinementSample(store, base, *prepared, root, fluxInput(view, FluxInput::duplicate));
        const auto failure = execution::executeSample(rejected, queue);
        require(!failure && failure.error().reason.find("overlapping refinement flux proposals") != std::string::npos,
                "S03 accepted duplicate contact work");
        require(store.read() == base && base->matter == view && base->time == *clock,
                "rejected flux changed the published view, revision or clock");
    }
    auto attempt = refinement::beginRefinementSample(
        store, base, *prepared, root, fluxInput(view, retry ? FluxInput::reordered : FluxInput::ordered));
    if (retry) {
        const auto paused = execution::executeSample(attempt, queue, 1);
        require(paused == execution::ExecutionStatus::paused && store.read() == base,
                "pausing the retried graph published a partial transfer");
    }
    const auto result = execution::executeSample(attempt, queue);
    if (!result) {
        throw std::runtime_error("S03 mixed flux failed: " + result.error().reason);
    }
    require(*result == execution::ExecutionStatus::committed, "mixed flux graph did not commit");
    const auto after = store.read();
    require(after != base && after->time == prepared->after &&
                after->matter->fields->revision == view->fields->revision + 1 &&
                after->continuation == base->continuation,
            "S03 did not publish exactly one new revision and the prepared clock together");
    return after;
}

world::MatterView makeStationaryContactPair(double internalEnergyJoules) {
    constexpr world::SpaceBox whole{{0, 0, -1}, {1, 1, 2}};
    const auto atRest = [internalEnergyJoules](double apexHeightMeters) -> world::MaterialPointInput {
        return {world::MaterialVolume{{world::Vector3Double{}, {1, 0, 0}, {0, 1, 0}, {0, 0, apexHeightMeters}}},
                {{firstComponent, 1}},
                internalEnergyJoules,
                {}};
    };
    const std::array bodies{atRest(2), atRest(-1)};
    return checked(world::makeMatterView(bodies, 41, {whole, 1, 200}), "commit stationary contact bodies");
}

void checkUnfundedMomentumReversal() {
    const auto view = makeStationaryContactPair(100);
    const auto& whole = view->layout.coverage;
    const auto clock = time::enterDayTime(time::deepTimeBoundary(1, 1).value()).value();
    const auto prepared = time::prepareDayTimeSample(clock, 2).value();
    const auto root = interval::rootInterval(560);
    const auto firstHalf = interval::intervalPart(root, 0, 2).value();
    const auto secondHalf = interval::intervalPart(root, 1, 2).value();
    const auto cut = interval::bindPosition(root, {1, 2}).value();
    // The first impulse has magnitude 1 kg m/s on each 1 kg body, hence at least 0.5 J of resolved motion.
    // The opposite impulse cancels the final momentum, so checking only the final state misses the unfunded motion.
    const auto propose = [=](const world::MatterView&, const graph::CalculationContext&) {
        return law::RefinementFluxBatch{{{coarsePoint, finePoints.front(), root, firstHalf, {}, 0, 0, {2, 0, 0}},
                                         {coarsePoint, finePoints.front(), root, secondHalf, {}, 0, 0, {-2, 0, 0}}},
                                        {}};
    };
    WorkQueue queue(1);
    for (const bool subdivide : {true, false}) {
        Store store({view, clock, 7});
        const auto base = store.read();
        law::RefinementInputs inputs{
            .requests =
                [=](const world::MatterView&, const graph::CalculationContext& context) {
                    if (!subdivide || context.interval != root) {
                        return std::vector<law::RefinementCandidate>{};
                    }
                    return std::vector{law::RefinementCandidate{
                        {"momentum reversal",
                         context.area,
                         root,
                         {whole, whole},
                         {"duration", "s", "impulse", 0, 1},
                         {law::ActivitySource::internalEvolution, 2, true, "prescribed midpoint of the reversal"},
                         {law::RefinementAxis::time, cut},
                         true},
                        {1, 0},
                        {}}};
                },
            .flux = propose};
        auto attempt = refinement::beginRefinementSample(store, base, prepared, root, std::move(inputs));
        const auto result = execution::executeSample(attempt, queue);
        const auto observed = store.read();
        const auto mode = subdivide ? "split interval" : "whole interval";
        require(!result, std::format("{} accepted unfunded opposite impulses at revision {}", mode,
                                     observed->matter->fields->revision));
        const auto& failure = result.error();
        const auto& nodes = law::RefinementGraph::plan.nodes;
        require(failure.occurrence.node < nodes.size() &&
                    nodes[failure.occurrence.node].name == "settleRefinementFluxes" &&
                    failure.reason.find("kinetic energy") != std::string::npos,
                std::format("{} must reject at flux settlement for missing kinetic energy, observed {}", mode,
                            failure.reason));
        require(attempt.counts.subdivisions == (subdivide ? 1U : 0U),
                std::format("{} made {} cuts", mode, attempt.counts.subdivisions));
        require(observed == base && observed->matter == view && observed->time == clock && observed->continuation == 7,
                std::format("{} rejection changed the committed sample", mode));
    }
}

void checkPartitionedHeatRounding() {
    const auto view = makeStationaryContactPair(1);
    const auto clock = time::enterDayTime(time::deepTimeBoundary(1, 1).value()).value();
    const auto prepared = time::prepareDayTimeSample(clock, 2).value();
    const auto root = interval::rootInterval(561);
    const auto firstHalf = interval::intervalPart(root, 0, 2).value();
    const auto secondHalf = interval::intervalPart(root, 1, 2).value();
    // The face area is 1/2 m^2. The rate is representable and transfers 1/4 J plus half an ULP at 1 J each second.
    constexpr double heatJoulesPerSquareMeterSecond = 0.5 + 0x1p-52;
    WorkQueue queue(1);
    const auto publishHeat = [&](bool partitioned) {
        law::RefinementInputs inputs{.flux = [=](const world::MatterView&, const graph::CalculationContext&) {
            law::RefinementFluxBatch batch{{{coarsePoint,
                                             finePoints.front(),
                                             root,
                                             partitioned ? firstHalf : root,
                                             {},
                                             heatJoulesPerSquareMeterSecond}},
                                           {}};
            if (partitioned) {
                batch.fluxes.push_back(
                    {coarsePoint, finePoints.front(), root, secondHalf, {}, heatJoulesPerSquareMeterSecond});
            }
            return batch;
        }};
        Store store({view, clock, 7});
        auto attempt = refinement::beginRefinementSample(store, store.read(), prepared, root, std::move(inputs));
        const auto result = execution::executeSample(attempt, queue);
        if (!result) {
            throw std::runtime_error("rounding control could not settle heat: " + result.error().reason);
        }
        const auto after = store.read();
        require(*result == execution::ExecutionStatus::committed && after->time == prepared.after &&
                    after->matter->fields->revision == view->fields->revision + 1,
                "rounding control must publish one complete sample");
        return after->matter;
    };
    const auto whole = publishHeat(false);
    const auto partitioned = publishHeat(true);
    compare(whole->fields->internalEnergyJoules.at(finePoints.front()), 1.5 + 0x1p-52, 0,
            "one heat interval recipient (J)");
    compare(partitioned->fields->internalEnergyJoules.at(finePoints.front()), 1.5 + 0x1p-52, 0,
            "two heat intervals recipient (J)");
    compare(whole->fields->internalEnergyJoules.at(coarsePoint), 0.5 - 0x1p-52, 0, "one heat interval donor (J)");
    compare(partitioned->fields->internalEnergyJoules.at(coarsePoint),
            whole->fields->internalEnergyJoules.at(coarsePoint), 0,
            "heat donor is invariant to proposal intervals (J)");
}

} // namespace

void checkFluxGraph() {
    const auto before = makeFluxFixture(0);
    const auto clean = executeFluxSample(before, false, 1);
    const auto retried = executeFluxSample(before, true, 2);
    checkFluxState(before, clean->matter, wholeWeightsSquareMeterSeconds);
    checkFluxState(before, retried->matter, wholeWeightsSquareMeterSeconds);
    require(clean->time == retried->time, "retry changed the final clock");
    requireSameFluxMatter(clean->matter, retried->matter);

    const auto separated = makeFluxFixture(gapMeters);
    const auto passed = executeFluxSample(separated, false, 1);
    requireSameFluxMatter(separated, passed->matter);
    checkFluxState(separated, passed->matter, gapWeightsSquareMeterSeconds);
    checkUnfundedMomentumReversal();
    checkPartitionedHeatRounding();
}
} // namespace derivean::engine::test::spatialAccuracy::flux
