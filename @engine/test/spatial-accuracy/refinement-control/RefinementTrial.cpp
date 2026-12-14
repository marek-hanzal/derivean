#include "RefinementTrial.hpp"

#include "../SpatialReadingFixtures.hpp"
#include "calculation-execution/fn/ExecuteSample.hpp"
#include "calculation-execution/schema/ExecutionFailure.hpp"
#include "calculation-graph/schema/CalculationContext.hpp"
#include "interval/fn/Intervals.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "refinement-execution/fn/BeginRefinementSample.hpp"
#include "refinement-execution/schema/RefinementLimits.hpp"
#include "refinement-request/schema/RefinementChange.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include "sample-time/schema/PreparedSample.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include "work-queue/service/WorkQueue.hpp"
#include <chrono>
#include <cstdint>
#include <ratio>
#include <stdexcept>
#include <string>
#include <utility>

namespace derivean::engine::test::spatialAccuracy::refinementControl {
ControlStore beginControlTrial(const world::MatterView& source) {
    namespace time = simulation::time;
    const auto boundary = time::deepTimeBoundary(1, 1);
    fixtures::require(boundary.has_value(), "refinement control trial has an invalid starting boundary");
    const auto day = time::enterDayTime(*boundary);
    fixtures::require(day.has_value(), "refinement control trial could not enter Day Time");
    return ControlStore{{source, *day, {}}};
}

PartitionMeasurement advanceControlTrial(ControlStore& store, simulation::refinement::RefinementRequestLaw request,
                                         refinement::RefinementLimits limits) {
    const auto base = store.read();
    const auto prepared = simulation::time::prepareDayTimeSample(base->time, 1);
    fixtures::require(prepared.has_value(), "refinement control trial has an invalid one-second time transition");
    const auto epoch = simulation::time::deepTimeBoundary(1, 1);
    fixtures::require(epoch.has_value(), "refinement control trial has an invalid Day Time epoch");
    const simulation::time::ExactSeconds offset = prepared->after.elapsedSeconds - epoch->elapsedSeconds;
    const auto relativeSecond = offset.convert_to<std::uint64_t>();
    const auto root = simulation::interval::rootInterval(relativeSecond);
    WorkQueue queue{1};
    const auto start = std::chrono::steady_clock::now();
    auto attempt = refinement::beginRefinementSample(
        store, base, *prepared, root, simulation::refinement::RefinementInputs{std::move(request), {}}, limits);
    const auto distinct = execution::executeSample(attempt, queue);
    if (!distinct) {
        throw std::runtime_error(distinct.error().reason);
    }
    const auto end = std::chrono::steady_clock::now();
    const auto view = store.read();
    fixtures::require(*distinct == execution::ExecutionStatus::committed && view != base &&
                          view->time == prepared->after &&
                          view->matter->fields->revision == base->matter->fields->revision + 1,
                      "refinement control trial did not commit exactly one prepared second and one revision");
    return {base->matter->fields->extents.size(),
            view->matter->fields->extents.size(),
            world::materialStorageBytes(*view->matter->fields) + world::indexStorageBytes(*view->matter),
            attempt.counts,
            std::chrono::duration<double, std::milli>(end - start).count(),
            relativeSecond};
}

simulation::refinement::RefinementCandidate makeControlCandidate(const simulation::graph::CalculationContext& context,
                                                                 world::SpaceBox region, world::SpaceBox reads,
                                                                 std::string_view observable, std::string_view unit,
                                                                 double tolerance, double error,
                                                                 simulation::refinement::ActivitySource source) {
    using namespace simulation::refinement;
    return {{"refinement control",
             context.area,
             context.interval,
             {region, reads},
             {std::string(observable), std::string(unit), "refinement control", 0, tolerance},
             {source, error, true, "prescribed control exceeds the local tolerance"},
             {RefinementAxis::space, {}},
             true},
            {1, 4096},
            {}};
}
} // namespace derivean::engine::test::spatialAccuracy::refinementControl
