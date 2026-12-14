#include "FluxGraphChecks.hpp"

#include "FluxFixture.hpp"
#include "FluxReference.hpp"
#include "calculation-execution/fn/ExecuteSample.hpp"
#include "calculation-execution/schema/ExecutionFailure.hpp"
#include "calculation-execution/service/SampleStore.hpp"
#include "calculation-graph/schema/CalculationContext.hpp"
#include "interval/fn/Intervals.hpp"
#include "refinement-execution/fn/BeginRefinementSample.hpp"
#include "refinement-graph/schema/RefinementFluxBatch.hpp"
#include "refinement-graph/schema/RefinementInputs.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include "sample-time/schema/SampleTime.hpp"
#include "spatial-accuracy/SpatialReadingFixtures.hpp"
#include "work-queue/service/WorkQueue.hpp"
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <stdexcept>
#include <string>
#include <utility>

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
}
} // namespace derivean::engine::test::spatialAccuracy::flux
