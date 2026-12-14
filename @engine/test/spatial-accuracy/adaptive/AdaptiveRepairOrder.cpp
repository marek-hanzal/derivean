#include "AdaptiveExecution.hpp"
#include "AdaptiveInputs.hpp"
#include "AdaptiveMatter.hpp"
#include "AdaptiveSignal.hpp"

#include "calculation-execution/schema/ExecutionCounts.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "matter-query/schema/PointReading.hpp"
#include "refinement-budget/schema/RefinementCandidate.hpp"
#include "refinement-evidence/schema/ActivitySource.hpp"
#include "refinement-graph/schema/RefinementInputs.hpp"
#include "spatial-accuracy/SpatialReadingFixtures.hpp"
#include "work-queue/service/WorkQueue.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <algorithm>
#include <cstddef>
#include <mutex>
#include <optional>
#include <vector>

namespace derivean::engine::test::spatialAccuracy::adaptive {
namespace {
using fixtures::checked;
using fixtures::compare;
using fixtures::require;

enum class FirstRepair { space, time };

struct ReverseOrder {
    std::size_t widestBatch = 0;

    void runBatch(std::size_t count, auto&& evaluate) {
        widestBatch = std::max(widestBatch, count);
        for (auto index = count; index > 0; --index) {
            evaluate(index - 1);
        }
    }
};

struct RepairRun {
    Store::View committed;
    execution::ExecutionCounts counts;
};

RepairRun runRepairs(const Store::Sample& initial, FirstRepair first, auto& queue, bool pause) {
    Store store(initial);
    const auto base = store.read();
    std::mutex observationLock;
    std::optional<FirstRepair> firstObserved;
    const auto requests = [&](const auto& matter, const auto& context) {
        const auto space = laneSpaceRequest(matter, context, 0, refinement::ActivitySource::internalEvolution);
        const bool time = context.physicalInterval.durationSeconds > 1;
        if (!time || !space) {
            const std::lock_guard lock(observationLock);
            if (!firstObserved) {
                firstObserved = time ? FirstRepair::space : FirstRepair::time;
            }
        }
        std::vector<refinement::RefinementCandidate> requested;
        if (time && (!space || first == FirstRepair::time)) {
            requested.push_back(laneTimeRequest(context));
        } else if (space) {
            requested.push_back(*space);
        }
        return requested;
    };

    auto attempt = beginLaneStep(store, {requests, acrossLaneContact}, 2);
    if (pause) {
        require(advance(attempt, queue, 0) == execution::ExecutionStatus::paused && store.read() == base,
                "zero evaluation allowance advanced adaptive state");
        std::size_t pauses = 0;
        while (advance(attempt, queue, 1) == execution::ExecutionStatus::paused) {
            require(store.read() == base && !attempt.published && ++pauses < 128,
                    "adaptive candidate escaped during a bounded execution slice");
        }
        require(pauses != 0, "adaptive exercise skipped pause and resume");
    } else {
        require(advance(attempt, queue) == execution::ExecutionStatus::committed, "adaptive repairs failed to commit");
    }
    const auto committed = store.read();
    require(firstObserved == first && attempt.counts.spatialRepairs != 0 && attempt.counts.subdivisions != 0 &&
                attempt.counts.acceptedIntervals == 2 &&
                committed->time.elapsedSeconds == base->time.elapsedSeconds + 2 &&
                committed->matter->fields->revision == base->matter->fields->revision + 1,
            "space and time were not repaired in the prescribed order over exactly one physical sample");
    compareLaneInventory(committed->matter);
    const auto source = checked(world::readAnalyticVolume(committed->matter, laneBox(0, 1)), "integrate flux source");
    const auto sink = checked(world::readAnalyticVolume(committed->matter, laneBox(1, 2)), "integrate flux sink");
    compare(source.internalEnergyJoules, 596, 1e-10, "source after adaptive sample in J");
    compare(sink.internalEnergyJoules, 604, 1e-10, "sink after adaptive sample in J");
    return {committed, attempt.counts};
}

Store::View continueRepair(const Store::View& sample, auto& queue) {
    Store store(*sample);
    auto step = beginLaneStep(store, {{}, acrossLaneContact}, 1);
    require(advance(step, queue) == execution::ExecutionStatus::committed, "adaptive continuation failed");
    return store.read();
}
} // namespace

void checkRepairOrders() {
    const auto initial = laneSample(makeLane());
    WorkQueue serial;
    WorkQueue workers(3);
    ReverseOrder reversed;
    const auto temporalFirst = runRepairs(initial, FirstRepair::time, serial, false);
    const auto spatialFirst = runRepairs(initial, FirstRepair::space, serial, false);
    const auto parallel = runRepairs(initial, FirstRepair::space, workers, false);
    const auto reordered = runRepairs(initial, FirstRepair::space, reversed, false);
    const auto paused = runRepairs(initial, FirstRepair::space, workers, true);
    require(reversed.widestBatch >= 2, "reverse order fixture never received a multi-node batch");
    for (const auto& replay : {parallel, reordered, paused}) {
        compareMatterBits(replay.committed->matter, spatialFirst.committed->matter);
        require(replay.committed->time == spatialFirst.committed->time &&
                    replay.committed->continuation == initial.continuation &&
                    replay.counts.refinedParents == spatialFirst.counts.refinedParents,
                "adaptive replay changed the clock, continuation or refinement work");
    }
    require(temporalFirst.committed->time == spatialFirst.committed->time &&
                temporalFirst.committed->continuation == spatialFirst.committed->continuation &&
                temporalFirst.committed->matter->fields->extents.size() ==
                    spatialFirst.committed->matter->fields->extents.size(),
            "spatial and temporal repair order changed accepted support or continuation");
    for (const double localMeters : {0.25, 0.75, 1.25, 1.75}) {
        const world::Vector3Double probe{laneOriginMeters.coordinateX + localMeters,
                                         laneOriginMeters.coordinateY + 0.625, laneOriginMeters.coordinateZ + 0.375};
        const auto first =
            checked(world::readPosition(temporalFirst.committed->matter, probe), "read time-first state");
        const auto second =
            checked(world::readPosition(spatialFirst.committed->matter, probe), "read space-first state");
        require(first.sample && second.sample, "a repair order lost a local energy probe");
        compare(first.sample->internalEnergyJoulesPerCubicMeter, second.sample->internalEnergyJoulesPerCubicMeter, 1e-9,
                "local energy density across repair orders in J/m³");
    }
    const auto directContinuation = continueRepair(spatialFirst.committed, serial);
    const auto replayContinuation = continueRepair(reordered.committed, workers);
    compareMatterBits(replayContinuation->matter, directContinuation->matter);
    require(replayContinuation->time == directContinuation->time &&
                replayContinuation->continuation == directContinuation->continuation,
            "adaptive continuation diverged after replay");
}
} // namespace derivean::engine::test::spatialAccuracy::adaptive
