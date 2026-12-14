#pragma once

#include "calculation-execution/fn/ExecuteSample.hpp"
#include "calculation-execution/service/SampleStore.hpp"
#include "interval/fn/Intervals.hpp"
#include "refinement-execution/fn/BeginRefinementSample.hpp"
#include "refinement-execution/schema/RefinementLimits.hpp"
#include "refinement-graph/schema/RefinementInputs.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include "sample-time/schema/ExactSeconds.hpp"
#include "sample-time/schema/SampleTime.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include "work-queue/service/WorkQueue.hpp"
#include <array>
#include <cstddef>
#include <cstdint>
#include <format>
#include <limits>
#include <stdexcept>
#include <utility>

namespace derivean::engine::test::spatialAccuracy::adaptive {
namespace refinement = simulation::refinement;
namespace clock = simulation::time;
using Store = execution::SampleStore<clock::SampleTime, std::array<std::uint64_t, 2>>;

[[nodiscard]] Store::Sample laneSample(world::MatterView matter);

inline auto beginLaneStep(Store& store, refinement::RefinementInputs inputs, const clock::ExactSeconds& seconds,
                          engine::refinement::RefinementLimits limits = {}) {
    const auto base = store.read();
    const auto prepared = clock::prepareDayTimeSample(base->time, seconds).value();
    return engine::refinement::beginRefinementSample(store, base, prepared,
                                                     simulation::interval::rootInterval(base->matter->fields->revision),
                                                     std::move(inputs), limits);
}

inline execution::ExecutionStatus advance(auto& attempt, auto& queue,
                                          std::size_t budget = std::numeric_limits<std::size_t>::max()) {
    const auto result = execution::executeSample(attempt, queue, budget);
    if (!result) {
        throw std::runtime_error(std::format("adaptive exercise failed: {}", result.error().reason));
    }
    return *result;
}

void checkRepairOrders();
void checkRejectionAndLateWork();
void checkRetainedDetail();
void checkNeighborRead();
void checkEquivalentRequests();
void checkSubstepRepair();
void checkSubstepStateBudget();
void checkAdmissionBudget(const Store::Sample& initial, WorkQueue& queue);
} // namespace derivean::engine::test::spatialAccuracy::adaptive
