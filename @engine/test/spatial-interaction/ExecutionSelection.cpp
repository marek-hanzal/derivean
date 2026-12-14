#include "ExecutionSelection.hpp"

#include "ExecutionFixture.hpp"
#include "interaction-execution/fn/MakeInteractionFluxLaw.hpp"
#include "interval/fn/Intervals.hpp"
#include "refinement-execution/fn/BeginRefinementSample.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include <algorithm>
#include <array>
#include <cstdio>
#include <format>

namespace derivean::engine::test::interaction::executionControl {
namespace {
namespace physics = simulation::refinement;

auto croppedEnergyLaw(WorkQueue& neighborhoodQueue, simulation::InteractionNeighborhoodQuery query,
                      std::size_t maximumQueries, world::SpaceBox appliedCrop) {
    return engine::interaction::makeInteractionFluxLaw(
        neighborhoodQueue, maximumQueries,
        [query](const auto&,
                const auto&) -> std::expected<std::array<simulation::InteractionNeighborhoodQuery, 1>, std::string> {
            return std::array{query};
        },
        [appliedCrop](const auto&, const auto& occurrence,
                      std::span<const simulation::InteractionNeighborhood> neighborhoods)
            -> std::expected<physics::RefinementFluxBatch, std::string> {
            require(neighborhoods.size() == 1, "expected one cropped query");
            const auto& reading = neighborhoods.front();
            const auto patch =
                std::ranges::find(reading.contacts.patches, 1U, &world::MatterContactPatch::oppositePoint);
            require(patch != reading.contacts.patches.end() && patch->areaSquareMeters == 0.75,
                    "the clipped triangle should retain 0.75 m² of its 1 m² face");
            physics::RefinementFluxBatch batch;
            auto flux = energyFlux(reading, 1, occurrence.interval, 1);
            flux.contact->region = appliedCrop;
            batch.fluxes.push_back(std::move(flux));
            batch.reads.push_back({occurrence.area, "cropped energy contact", reading.query.supportMeters});
            return batch;
        });
}
} // namespace

void checkContactSelection() {
    namespace clock = simulation::time;

    Store store{initialSample(clock::TimeMode::DayTime)};
    const auto original = store.read();
    const auto prepared = checked(clock::prepareDayTimeSample(original->time, 2), "prepare cropped contact control");
    const auto root = simulation::interval::rootInterval(original->matter->fields->revision);
    const auto crop = world::SpaceBox{wholePair.lowerMeters, {1, 1, 1}};
    const auto query = simulation::InteractionNeighborhoodQuery{0, {}, 3, crop};

    WorkQueue executive;
    WorkQueue neighborhoodQueue{2};
    const auto law = croppedEnergyLaw(neighborhoodQueue, query, 1, crop);
    const auto overBudget = croppedEnergyLaw(neighborhoodQueue, query, 0, crop);
    const auto denied = overBudget(original->matter, {1, root, prepared.physical, 0});
    require(!denied && denied.error().contains("query limit"), "a query above the fixed limit was evaluated");

    const auto widen = croppedEnergyLaw(neighborhoodQueue, query, 1, wholePair);
    const auto widened = widen(original->matter, {1, root, prepared.physical, 0});
    require(!widened && widened.error().contains("crop"), "the adapter promoted a cropped reading to its whole face");

    auto staleBatch = checked(law(original->matter, {1, root, prepared.physical, 0}),
                              "capture the contact selection before replacing the sample");
    const auto archive = archiveSample(*original);
    store.replace(restoreSample(archive));
    const auto base = store.read();
    auto reuseOldBatch = [staleBatch = std::move(staleBatch)](const auto&, const auto&) mutable {
        return std::move(staleBatch);
    };
    auto wrongSource =
        engine::refinement::beginRefinementSample(store, base, prepared, root, {{}, std::move(reuseOldBatch)});
    const auto rejected = execution::executeSample(wrongSource, executive);
    require(!rejected && !wrongSource.published && store.read() == base && archiveSample(*base) == archive,
            "S09e accepted a contact selection from an obsolete matter view with identical stored bits");

    auto current = engine::refinement::beginRefinementSample(store, base, prepared, root, {{}, law});
    const auto accepted = execution::executeSample(current, executive);
    require(accepted == execution::ExecutionStatus::committed,
            accepted ? "crop did not commit" : accepted.error().reason);
    const auto& internalJoules = store.read()->matter->fields->internalEnergyJoules;
    require(internalJoules[0] == 98.5 && internalJoules[1] == 121.5,
            std::format("0.75 m² at 1 W/m² for 2 s should transfer 1.5 J, got {:.17g} and {:.17g} J", internalJoules[0],
                        internalJoules[1]));
    std::printf("execution selection | stale view rejected (%s) | current 0.75 m^2 crop transferred 1.5 J\n",
                rejected.error().reason.c_str());
}
} // namespace derivean::engine::test::interaction::executionControl
