#include "AdaptiveExecution.hpp"
#include "AdaptiveInputs.hpp"
#include "AdaptiveMatter.hpp"

#include "calculation-execution/schema/ExecutionCounts.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "matter-query/schema/PointReading.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "refinement-budget/schema/RefinementCandidate.hpp"
#include "refinement-evidence/schema/ActivitySource.hpp"
#include "spatial-accuracy/SpatialReadingFixtures.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include "work-queue/service/WorkQueue.hpp"
#include <algorithm>
#include <array>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <optional>
#include <ratio>
#include <vector>

namespace derivean::engine::test::spatialAccuracy::adaptive {
namespace {
using fixtures::checked;
using fixtures::compare;
using fixtures::require;

constexpr std::array stations{0.0, 1.0, 2.0};
constexpr std::array route{0.0, 1.0, 2.0, 1.0, 0.0};

struct RetainedWork {
    std::uint64_t copiedFieldBytes = 0;
    std::uint64_t localEvaluations = 0;
    std::uint64_t invalidatedReaders = 0;
    std::uint64_t peakCandidateBytes = 0;
};

auto requestsAt(double startMeters, refinement::ActivitySource activity) {
    return [=](const auto& matter, const auto& context) {
        std::vector<refinement::RefinementCandidate> requested;
        if (const auto candidate = laneSpaceRequest(matter, context, startMeters, activity)) {
            requested.push_back(*candidate);
        }
        return requested;
    };
}

std::size_t retainedBytes(const world::MatterView& matter) {
    return world::materialStorageBytes(*matter->fields) + world::indexStorageBytes(*matter);
}

void checkRetainedGradient(const world::MatterView& matter) {
    // At local Y = 1/2, Z = 1/8, both probes originally occupy the tetrahedron ordered X, Y, Z.
    // Its X centroid is 3/4 m, putting the probes at +/- 1/8 m from the affine reference.
    for (const double offsetMeters : {-0.125, 0.125}) {
        const world::Vector3Double positionMeters{laneOriginMeters.coordinateX + 0.75 + offsetMeters,
                                                  laneOriginMeters.coordinateY + 0.5,
                                                  laneOriginMeters.coordinateZ + 0.125};
        const auto sample = checked(world::readPosition(matter, positionMeters), "read retained affine energy");
        require(sample.sample.has_value(), "retained affine probe lost its occupied support");
        compare(sample.sample->internalEnergyJoulesPerCubicMeter, 600 + 12 * offsetMeters, 1e-10,
                "retained affine energy density in J/m³");
    }
}

void traverse(Store& store, WorkQueue& queue, bool firstTrip, RetainedWork& work) {
    for (std::size_t visit = 0; visit < route.size(); ++visit) {
        const double station = route[visit];
        const auto activity =
            visit == 0 ? refinement::ActivitySource::internalEvolution : refinement::ActivitySource::incomingTransfer;
        const auto before = store.read();
        auto attempt = beginLaneStep(store, {requestsAt(station, activity), {}}, 1);
        require(advance(attempt, queue) == execution::ExecutionStatus::committed, "lane passage did not commit");
        const auto after = store.read();
        const auto expectedParents = firstTrip && visit < stations.size() ? 6U : 0U;
        require(attempt.counts.refinedParents == expectedParents &&
                    after->matter->fields->extents.size() == before->matter->fields->extents.size() + expectedParents,
                "passage missed a fresh station or subdivided a previously resolved station");
        work.copiedFieldBytes += attempt.counts.copiedFieldBytes;
        work.localEvaluations += attempt.counts.evaluations;
        work.invalidatedReaders += attempt.counts.invalidatedReaders;
        work.peakCandidateBytes = std::max(work.peakCandidateBytes, attempt.counts.peakCandidateBytes);
    }
}

struct QuietCost {
    double medianMicroseconds;
    execution::ExecutionCounts counts;
};

QuietCost measureQuiet(const Store::View& sample, WorkQueue& queue) {
    const auto requests = [](const auto& matter, const auto& context) {
        for (const double station : stations) {
            require(!laneSpaceRequest(matter, context, station, std::nullopt),
                    "certifiably quiet lane requested more refinement");
        }
        return std::vector<refinement::RefinementCandidate>{};
    };
    execution::ExecutionCounts counts;
    std::array<double, 7> times;
    for (auto& elapsedMicroseconds : times) {
        Store store(*sample);
        auto attempt = beginLaneStep(store, {requests, {}}, 1);
        const auto start = std::chrono::steady_clock::now();
        const auto outcome = advance(attempt, queue);
        elapsedMicroseconds =
            std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now() - start).count();
        require(outcome == execution::ExecutionStatus::committed && attempt.counts.spatialRepairs == 0 &&
                    store.read()->matter->fields->extents.size() == sample->matter->fields->extents.size(),
                "quiescence changed the retained partition");
        counts = attempt.counts;
    }
    std::ranges::sort(times);
    return {times[times.size() / 2], counts};
}
} // namespace

void checkRetainedDetail() {
    Store store(laneSample(makeLane()));
    const auto initial = store.read();
    WorkQueue queue;
    RetainedWork firstTrip;
    RetainedWork repeatTrip;
    traverse(store, queue, true, firstTrip);
    const auto retained = store.read();
    traverse(store, queue, false, repeatTrip);
    const auto repeated = store.read();
    compareLaneInventory(retained->matter);
    compareLaneInventory(repeated->matter);
    checkRetainedGradient(retained->matter);
    checkRetainedGradient(repeated->matter);
    require(retainedBytes(retained->matter) > retainedBytes(initial->matter) &&
                retainedBytes(repeated->matter) == retainedBytes(retained->matter) && firstTrip.copiedFieldBytes > 0 &&
                firstTrip.peakCandidateBytes > 0,
            "refinement storage either did not grow or continued growing on the same route");
    const auto coarseCost = measureQuiet(initial, queue);
    const auto retainedCost = measureQuiet(repeated, queue);
    std::printf(
        "S09e passage | volumes %zu -> %zu -> %zu | retained bytes %zu -> %zu | first/repeat copied %llu/%llu B, "
        "evaluations %llu/%llu, reader invalidations %llu/%llu, peak candidate %llu/%llu B\n",
        initial->matter->fields->extents.size(), retained->matter->fields->extents.size(),
        repeated->matter->fields->extents.size(), retainedBytes(initial->matter), retainedBytes(repeated->matter),
        static_cast<unsigned long long>(firstTrip.copiedFieldBytes),
        static_cast<unsigned long long>(repeatTrip.copiedFieldBytes),
        static_cast<unsigned long long>(firstTrip.localEvaluations),
        static_cast<unsigned long long>(repeatTrip.localEvaluations),
        static_cast<unsigned long long>(firstTrip.invalidatedReaders),
        static_cast<unsigned long long>(repeatTrip.invalidatedReaders),
        static_cast<unsigned long long>(firstTrip.peakCandidateBytes),
        static_cast<unsigned long long>(repeatTrip.peakCandidateBytes));
    std::printf("S09e quiet step | coarse/retained %.1f/%.1f µs, evaluations %llu/%llu, copied %llu/%llu B\n",
                coarseCost.medianMicroseconds, retainedCost.medianMicroseconds,
                static_cast<unsigned long long>(coarseCost.counts.evaluations),
                static_cast<unsigned long long>(retainedCost.counts.evaluations),
                static_cast<unsigned long long>(coarseCost.counts.copiedFieldBytes),
                static_cast<unsigned long long>(retainedCost.counts.copiedFieldBytes));
}
} // namespace derivean::engine::test::spatialAccuracy::adaptive
