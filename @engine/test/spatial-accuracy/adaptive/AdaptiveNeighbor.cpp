#include "AdaptiveExecution.hpp"
#include "AdaptiveInputs.hpp"
#include "AdaptiveMatter.hpp"
#include "AdaptiveSignal.hpp"

#include "matter-query/fn/ReadMatter.hpp"
#include "refinement-budget/schema/RefinementCandidate.hpp"
#include "refinement-evidence/schema/ActivitySource.hpp"
#include "refinement-flux/schema/RefinementFlux.hpp"
#include "refinement-graph/schema/RefinementInputs.hpp"
#include "spatial-accuracy/SpatialReadingFixtures.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include "work-queue/service/WorkQueue.hpp"
#include <algorithm>
#include <cstddef>
#include <mutex>
#include <string>
#include <utility>
#include <vector>

namespace derivean::engine::test::spatialAccuracy::adaptive {
namespace {
using fixtures::checked;
using fixtures::compare;
using fixtures::require;

constexpr double coarseFluxJoulesPerSquareMeterSecond = 1;

constexpr double narrowReachMeters = 0.375;
constexpr double wideReachMeters = 0.875;

auto neighborObservation(const auto& context, const auto& region, std::string name, std::size_t ownerCount) {
    const refinement::AccuracyRequest request{
        std::move(name),
        context.area,
        context.interval,
        region,
        {"owner count", "1", "neighbor-work", 1, 100},
        {refinement::ActivitySource::incomingTransfer, static_cast<double>(ownerCount), false,
         "neighbor stencil measure within its declared budget"},
        {refinement::RefinementAxis::space, std::nullopt},
        false,
    };
    return refinement::RefinementCandidate{request, {1, 0}, {}};
}

Store::View runNeighbor(Store& store, bool reverse, world::MatterView& workingPartition, std::size_t initialNarrow,
                        std::size_t initialWide) {
    const auto base = store.read();
    const auto narrow = laneRegion(1, narrowReachMeters);
    const auto wide = laneRegion(1, wideReachMeters);
    std::mutex observedPartition;
    const auto requests = [&](const auto& matter, const auto& context) {
        std::vector requested{
            neighborObservation(context, narrow, "narrow-neighbor", countLaneOwners(matter, narrow.reads)),
            neighborObservation(context, wide, "wide-neighbor", countLaneOwners(matter, wide.reads)),
        };
        if (const auto change = laneSpaceRequest(matter, context, 0, refinement::ActivitySource::incomingTransfer)) {
            requested.push_back(*change);
        }
        if (reverse) {
            std::ranges::reverse(requested);
        }
        return requested;
    };
    const auto flux = [&](const auto& matter, const auto& context) {
        require(countLaneOwners(matter, narrow.reads) == initialNarrow,
                "refining the first metre changed a narrow neighbor read");
        auto proposal = acrossLaneContact(matter, context);
        if (countLaneOwners(matter, wide.reads) > initialWide) {
            const std::lock_guard lock(observedPartition);
            workingPartition = matter;
        } else {
            for (auto& patch : proposal.fluxes) {
                patch.internalEnergyJoulesPerSquareMeterSecond = coarseFluxJoulesPerSquareMeterSecond;
            }
        }
        const auto left = checked(world::readAnalyticVolume(matter, laneBox(2, 3)), "locate near side of the gap");
        const auto right = checked(world::readAnalyticVolume(matter, laneBox(detachedStartMeters, laneEndMeters)),
                                   "locate far side of the gap");
        require(!left.contributions.empty() && !right.contributions.empty(), "gap test lost an occupied endpoint");
        proposal.fluxes.push_back({left.contributions.front().point,
                                   right.contributions.front().point,
                                   context.interval,
                                   context.interval,
                                   {},
                                   100});
        return proposal;
    };
    WorkQueue queue(2);
    auto step = beginLaneStep(store, {requests, flux}, 1);
    require(advance(step, queue) == execution::ExecutionStatus::committed && store.read() != base,
            "neighbor calculation did not commit");
    if (step.counts.spatialRepairs != 0) {
        require(step.counts.invalidatedReaders == 2, "S03 missed the different-reach neighbor dependency");
    }
    const auto sink =
        checked(world::readAnalyticVolume(store.read()->matter, laneBox(1, 2)), "integrate neighbor sink");
    compare(sink.internalEnergyJoules, 602, 1e-10, "neighbor after one accepted interval in J");
    const auto detached =
        checked(world::readAnalyticVolume(store.read()->matter, laneBox(detachedStartMeters, laneEndMeters)),
                "integrate the body across the gap");
    compare(detached.internalEnergyJoules, 600, 1e-10, "body across the wide read gap in J");
    return store.read();
}
} // namespace

void checkNeighborRead() {
    const auto initial = laneSample(makeLane());
    Store normal(initial);
    Store reverse(initial);
    world::MatterView partition;
    const auto narrowCount = countLaneOwners(initial.matter, laneRegion(1, narrowReachMeters).reads);
    const auto wideCount = countLaneOwners(initial.matter, laneRegion(1, wideReachMeters).reads);
    const auto result = runNeighbor(normal, false, partition, narrowCount, wideCount);
    require(partition != nullptr, "the wider neighbor read missed the changed partition");
    auto coldStart = initial;
    coldStart.matter = checked(world::rebuildIndex(partition, partition->layout), "rebuild the cold neighbor index");
    Store cold(coldStart);
    const auto reordered = runNeighbor(reverse, true, partition, narrowCount, wideCount);
    const auto fresh = runNeighbor(cold, false, partition, narrowCount, wideCount);
    compareMatterBits(result->matter, reordered->matter);
    compareMatterBits(result->matter, fresh->matter);
    require(result->time == fresh->time && result->continuation == fresh->continuation,
            "neighbor cache replay changed the clock or continuation");
}
} // namespace derivean::engine::test::spatialAccuracy::adaptive
