#include "MechanicsPressure.hpp"

#include "MechanicsPressureFixture.hpp"
#include "MechanicsPressureLaw.hpp"
#include "calculation-execution/fn/ExecuteSample.hpp"
#include "calculation-execution/schema/ExecutionFailure.hpp"
#include "calculation-execution/service/SampleStore.hpp"
#include "interval/fn/Intervals.hpp"
#include "refinement-execution/fn/BeginRefinementSample.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include "sample-time/schema/SampleTime.hpp"
#include "spatial-accuracy/SpatialReadingFixtures.hpp"
#include "spatial-accuracy/flux/FluxReference.hpp"
#include "work-queue/service/WorkQueue.hpp"
#include <array>
#include <cstddef>
#include <cstdint>
#include <format>
#include <stdexcept>
#include <string>

namespace derivean::engine::test::interaction {
namespace {
using namespace spatialAccuracy::fixtures;
using spatialAccuracy::flux::requireSameFluxMatter;
namespace time = simulation::time;
namespace interval = simulation::interval;
using Store = execution::SampleStore<time::SampleTime, std::uint64_t>;

Store::View executePressure(const PressureFixture& fixture, const PressureRun& run, std::size_t participants,
                            bool retry = false) {
    const auto boundary = time::deepTimeBoundary(1, 1);
    require(boundary.has_value(), "construct the final Deep Time boundary for the pressure pair");
    const auto clock = time::enterDayTime(*boundary);
    require(clock.has_value(), "enter Day Time for the pressure pair");
    const auto prepared = time::prepareDayTimeSample(*clock, time::ExactSeconds{1, 10});
    require(prepared.has_value(), "prepare exactly 0.1 s for prescribed pressure");
    const auto root = interval::rootInterval(509);
    Store store({fixture.initial, *clock, 17});
    const auto base = store.read();
    WorkQueue queue(participants);
    WorkQueue readingQueue(participants);
    if (retry) {
        auto failing = run;
        failing.rejectAfterFirstSubstep = true;
        auto rejected = refinement::beginRefinementSample(
            store, base, *prepared, root,
            prescribedPressureInputs(fixture, failing, root, prepared->physical, readingQueue));
        const auto failure = execution::executeSample(rejected, queue);
        require(!failure && failure.error().reason.find("kinetic energy") != std::string::npos &&
                    rejected.counts.acceptedIntervals == 1,
                !failure
                    ? std::format(
                          "unfunded second pressure substep did not reject as expected after {} private intervals: {}",
                          rejected.counts.acceptedIntervals, failure.error().reason)
                    : "pressure sample committed its unfunded second substep");
        require(store.read() == base && base->matter == fixture.initial && base->time == *clock &&
                    base->continuation == 17,
                "rejected pressure attempt changed the published fields, time or continuation");
    }

    auto attempt = refinement::beginRefinementSample(
        store, base, *prepared, root, prescribedPressureInputs(fixture, run, root, prepared->physical, readingQueue));
    const double appliedDirection = fixture.gapMeters == 0 ? run.direction : 0;
    constexpr std::array prefixArealImpulse{2.5, 7.5};
    for (std::size_t evaluation = 0; evaluation < 64; ++evaluation) {
        const auto previousIntervals = attempt.counts.acceptedIntervals;
        const auto result = execution::executeSample(attempt, queue, 1);
        require(result.has_value(),
                !result ? std::format("pressure settlement failed in {}: {}", run.name, result.error().reason) : "");
        if (*result == execution::ExecutionStatus::committed) {
            const auto published = store.read();
            require(published != base && published->time == prepared->after &&
                        published->continuation == base->continuation &&
                        published->matter->fields->revision == base->matter->fields->revision + 1,
                    "pressure did not publish one material revision with the full sample time");
            require(attempt.counts.subdivisions == (run.substeps ? 2U : 0U) &&
                        attempt.counts.acceptedIntervals == (run.substeps ? 3U : 1U),
                    std::format("{} accepted {} pressure intervals after {} cuts", run.name,
                                attempt.counts.acceptedIntervals, attempt.counts.subdivisions));
            checkPressureBalance(fixture, published->matter, appliedDirection * 10, run.name);
            return published;
        }
        require(*result == execution::ExecutionStatus::paused && store.read() == base,
                "a paused pressure sample published a private substep");
        if (run.substeps && attempt.counts.acceptedIntervals > previousIntervals &&
            attempt.counts.acceptedIntervals <= prefixArealImpulse.size()) {
            require(attempt.working.has_value(), "accepted pressure substep did not leave a private state");
            checkPressureBalance(fixture, attempt.working->matter,
                                 appliedDirection * prefixArealImpulse[attempt.counts.acceptedIntervals - 1],
                                 "private prefix");
        }
    }
    throw std::runtime_error("pressure sample exceeded its 64 restricted execution evaluations");
}
} // namespace

void checkMechanicsPressure() {
    const auto pair = makePressureFixture(false, 0);
    executePressure(pair, {.name = "100 Pa for 0.1 s across 1 m^2"}, 1);
    executePressure(pair, {.name = "reversed physical direction", .direction = -1}, 1);

    const auto partitioned = makePressureFixture(true, 0);
    const auto clean = executePressure(partitioned, {.name = "bilateral 1/8, 3/8, 1/2 m^2", .substeps = true}, 1);
    const auto retried = executePressure(partitioned,
                                         {.name = "unilateral after rejection, reversed proposals",
                                          .substeps = true,
                                          .unilateralSearch = true,
                                          .reverseProposal = true},
                                         4, true);
    requireSameFluxMatter(clean->matter, retried->matter);
    require(clean->time == retried->time && clean->continuation == retried->continuation,
            "successful pressure replay changed the clock or continuation");

    const auto translating = makePressureFixture(true, 0, 2);
    executePressure(translating, {.name = "2 m/s tangential translation under normal load", .substeps = true}, 2);

    const auto vacuum = makePressureFixture(true, pressureFixtureGapMeters);
    const auto noTransfer = executePressure(vacuum, {.name = "15.625 mm vacuum gap", .substeps = true}, 2);
    requireSameFluxMatter(vacuum.initial, noTransfer->matter);
}
} // namespace derivean::engine::test::interaction
