#include "ExecutionIsolation.hpp"

#include "ExecutionFixture.hpp"
#include "interaction-execution/fn/MakeInteractionFluxLaw.hpp"
#include "interval/fn/Intervals.hpp"
#include "refinement-evidence/schema/ActivitySource.hpp"
#include "refinement-execution/fn/BeginRefinementSample.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include <array>
#include <cstdio>
#include <format>
#include <optional>

namespace derivean::engine::test::interaction::executionControl {
namespace {
namespace physics = simulation::refinement;

void checkEmptyBatch() {
    for (const auto threads : {1U, 4U}) {
        WorkQueue queue{threads};
        std::size_t visited = 0;
        const auto read = [&](unsigned value) {
            ++visited;
            return std::expected<unsigned, std::string>{value};
        };
        bool rejected = false;
        queue.runBatch(2, [&](std::size_t index) {
            if (index == 0) {
                try {
                    const auto recursive =
                        engine::interaction::evaluateInteractionSlots(queue, std::span<const unsigned>{}, read);
                    require(recursive.has_value(), recursive ? "" : recursive.error());
                } catch (const std::logic_error& failure) {
                    rejected = std::string_view{failure.what()}.contains("active batch");
                }
            }
        });
        require(
            rejected && visited == 0,
            std::format("empty recursive neighborhood submission escaped the queue guard with {} threads", threads));
        const auto result = engine::interaction::evaluateInteractionSlots(queue, std::span<const unsigned>{}, read);
        require(result && result->empty() && visited == 0,
                "an idle queue could not complete its empty neighborhood batch");
    }
}

std::vector<physics::RefinementCandidate> splitUpperOwner(const world::MatterView& source,
                                                          const simulation::graph::CalculationContext& occurrence) {
    constexpr world::SpaceBox upperSupport{{0, 0, 0.25}, {2, 1, 1}};
    if (source->fields->extents.size() != 2) {
        return {};
    }
    return {{{
                 "spatial interaction private remap",
                 occurrence.area,
                 occurrence.interval,
                 {upperSupport, upperSupport},
                 {"owner volume", "m³", "isolation control", 0, 0.25},
                 {physics::ActivitySource::internalEvolution, 1.0 / 3, true, "prescribed spatial refinement"},
                 {physics::RefinementAxis::space, std::nullopt},
                 true,
             },
             {1, 0},
             {}}};
}

auto unforcedExchangeLaw(WorkQueue& readingQueue, double initialExchangeJoules, bool readsNeighbor,
                         std::optional<world::SpaceBox> readFootprint, std::vector<world::MatterView>& observed) {
    return engine::interaction::makeInteractionFluxLaw(
        readingQueue, 1,
        [readsNeighbor](const auto&, const auto&)
            -> std::expected<std::vector<simulation::InteractionNeighborhoodQuery>, std::string> {
            std::vector<simulation::InteractionNeighborhoodQuery> queries;
            if (readsNeighbor) {
                constexpr world::SpaceBox belowContact{{0, 0, -0.75}, {0.5, 0.5, -0.25}};
                queries.push_back({1, {}, 3, belowContact});
            }
            return queries;
        },
        [&observed, initialExchangeJoules, readsNeighbor,
         readFootprint](const world::MatterView& source, const simulation::graph::CalculationContext& occurrence,
                        std::span<const simulation::InteractionNeighborhood> neighborhoods)
            -> std::expected<physics::RefinementFluxBatch, std::string> {
            require(neighborhoods.size() == static_cast<std::size_t>(readsNeighbor),
                    "the energy exchange did not receive the planned number of neighborhoods");
            const auto owners = source->fields->extents.size();
            if (readsNeighbor) {
                require(neighborhoods.front().matter == source && neighborhoods.front().candidates.size() == owners,
                        "the remote neighborhood did not read the current partition");
            }
            observed.push_back(source);

            physics::RefinementFluxBatch batch;
            batch.energyExchanges.push_back({0, owners == 2 ? initialExchangeJoules : 0});
            if (readFootprint) {
                batch.reads.push_back({occurrence.area, "neighbor sphere search", *readFootprint});
            }
            return batch;
        });
}

void checkUnforcedExchange(double joules) {
    namespace clock = simulation::time;
    Store store{initialSample(clock::TimeMode::DayTime)};
    const auto base = store.read();
    const auto prepared = checked(clock::prepareDayTimeSample(base->time, 1), "prepare an unforced energy exchange");
    WorkQueue executive;
    WorkQueue readingQueue;
    std::vector<world::MatterView> observed;
    const auto law = unforcedExchangeLaw(readingQueue, joules, false, {}, observed);
    auto attempt = engine::refinement::beginRefinementSample(
        store, base, prepared, simulation::interval::rootInterval(base->matter->fields->revision), {{}, law});
    const auto result = execution::executeSample(attempt, executive);
    if (joules == 0) {
        require(result == execution::ExecutionStatus::committed && store.read()->time == prepared.after,
                "S03 rejected a valid energy-only law without a neighborhood or contact");
    } else {
        require(!result && result.error().reason.contains("kinetic energy change") && store.read() == base,
                "the energy-only proposal did not reach S09e's kinetic balance");
    }
    require(observed.size() == 1 && observed.front() == base->matter && !attempt.working && attempt.groups.empty(),
            "a completed or rejected energy-only attempt retained its working state");
}

void checkPrivateRemap(bool reportRead) {
    namespace clock = simulation::time;
    Store store{initialSample(clock::TimeMode::DayTime)};
    const auto base = store.read();
    const auto prepared = checked(clock::prepareDayTimeSample(base->time, 1), "prepare a spatial remap");
    WorkQueue executive{2};
    WorkQueue readingQueue{2};
    std::vector<world::MatterView> observed;
    constexpr world::SpaceBox sphereEnclosure{{-4, -4, -4}, {4, 4, 4}};
    const auto law = unforcedExchangeLaw(readingQueue, 1, true,
                                         reportRead ? std::optional{sphereEnclosure} : std::nullopt, observed);
    auto attempt = engine::refinement::beginRefinementSample(
        store, base, prepared, simulation::interval::rootInterval(base->matter->fields->revision),
        {splitUpperOwner, law});
    const auto result = execution::executeSample(attempt, executive);
    require(result == execution::ExecutionStatus::committed,
            result ? "the remap control did not commit" : result.error().reason);
    require(observed.size() == 2 && observed.front() == base->matter && observed.back() != base->matter &&
                observed.back()->fields->revision == base->matter->fields->revision &&
                observed.back()->fields->extents.size() == 3 && attempt.counts.spatialRepairs == 1,
            "the private remap did not rebuild the speculative neighborhood and energy-only proposal");
    require(attempt.counts.invalidatedReaders == (reportRead ? 2 : 1),
            std::format("reporting the remote sphere left {} recorded readers affected",
                        attempt.counts.invalidatedReaders));
    require(store.read()->matter->fields->internalEnergyJoules == observed.back()->fields->internalEnergyJoules &&
                store.read()->time == prepared.after && store.read()->continuation == base->continuation,
            "the speculative unbalanced energy survived the private remap");
}

void checkReplacementDuringBatch() {
    namespace clock = simulation::time;
    Store store{initialSample(clock::TimeMode::DayTime)};
    const auto base = store.read();
    const auto prepared = checked(clock::prepareDayTimeSample(base->time, 1), "prepare a superseded energy exchange");
    const auto archive = archiveSample(*base);
    auto restored = restoreSample(archive);
    WorkQueue executive{2};
    WorkQueue readingQueue{2};
    std::vector<world::MatterView> observed;
    const auto law = unforcedExchangeLaw(readingQueue, 1, true, wholePair, observed);
    const auto replaceBeforeCollection = [&](const auto& source, const auto& occurrence) {
        auto batch = law(source, occurrence);
        store.replace(std::move(restored));
        return batch;
    };
    auto attempt = engine::refinement::beginRefinementSample(
        store, base, prepared, simulation::interval::rootInterval(base->matter->fields->revision),
        {{}, replaceBeforeCollection});
    const auto result = execution::executeSample(attempt, executive);
    require(!result && result.error().reason.contains("superseded") && !attempt.published && !attempt.working &&
                attempt.groups.empty() && observed.size() == 1 && observed.front() == base->matter &&
                store.read() != base && archiveSample(*store.read()) == archive,
            "a stale in-flight neighborhood batch reached collection or modified its replacement");
}

} // namespace

void checkInteractionIsolation() {
    checkEmptyBatch();
    checkUnforcedExchange(0);
    checkUnforcedExchange(1);
    checkPrivateRemap(false);
    checkPrivateRemap(true);
    checkReplacementDuringBatch();
    std::puts("execution isolation | empty recursion rejected | energy-only balance checked | remap and in-flight "
              "replacement discarded old work");
}
} // namespace derivean::engine::test::interaction::executionControl
