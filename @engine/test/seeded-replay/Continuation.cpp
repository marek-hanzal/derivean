#include "Continuation.hpp"
#include "Evolution.hpp"
#include "calculation-acceptance/Expect.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include "seeded-planet/fn/InitializePlanet.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include <cstdio>
#include <limits>

namespace derivean::engine::test {
namespace {
using seededPlanet::Store;
using simulation::initialMixing::Settings;

struct ObservedQueue {
    WorkQueue& workers;
    const Store& store;
    Store::View visible;
    std::size_t materialBatches = 0;

    void runBatch(std::size_t count, auto&& evaluate) {
        const auto inspect = [&] {
            require(store.read() == visible, "S08 exposed a partial planet during initialization");
        };
        inspect();
        workers.runBatch(count, [&](std::size_t index) {
            evaluate(index);
            if (index == count / 2) {
                inspect();
            }
        });
        inspect();
        if (count > 1) {
            ++materialBatches;
        }
    }
};

auto initialize(Store& store, WorkQueue& workers, std::size_t shellCount, Settings settings) {
    const auto base = store.read();
    ObservedQueue observed{workers, store, base};
    auto result = seededPlanet::initializePlanet(store, base, observed, 1, {}, shellCount, 0, 0, 1. / 3, settings);
    if (observed.materialBatches != 2) {
        throw std::runtime_error(std::format("S08 expected S04 work before and after the exchange, got {} batches ({})",
                                             observed.materialBatches, result ? "accepted" : result.error().reason));
    }
    return result;
}

void checkMixture(const world::MaterialFields& fields, double initialFraction) {
    double largestChange = 0;
    for (std::size_t point = 0; point < fields.extents.size(); ++point) {
        const auto components = world::pointComponents(fields, point);
        const auto iron =
            std::ranges::find(components, simulation::thermodynamics::ironComponent, &world::ComponentMass::component);
        require(iron != components.end(), "S08 replay lost iron");
        const auto fraction = iron->kilograms / world::componentMassKilograms(components);
        largestChange = std::max(largestChange, std::abs(fraction - initialFraction));
    }
    // A homogeneous S07 projection can differ by up to eight epsilons (docs/initial-graph.md).
    require(largestChange > 8 * std::numeric_limits<double>::epsilon(), "S08 replay needs a nonzero initial exchange");
}

void checkRollback(Store& store, WorkQueue& workers) {
    const auto before = store.read();
    const auto fields = *before->matter->fields;
    const auto time = before->time;
    require(time.mode == simulation::time::TimeMode::DayTime && fields.revision == 3,
            "S08 rollback needs an evolved Day Time sample");
    const auto rejected = initialize(store, workers, 3, {8, 1, 3'000'000});
    const auto current = store.read();
    require(!rejected, "S08 published an inadmissible exchange");
    require(current == before && current->time == time, "failed S08 replacement changed the live sample or clock");
    compareMatter(*current->matter->fields, fields);
    const auto& reason = rejected.error().reason;
    require(reason.contains("After exchange. S04 shell 0 point 2 ") && reason.contains("component 2 ") &&
                reason.contains("component 3 ") && reason.contains("No occupied solution") && reason.contains(" m³") &&
                reason.contains(" kg") && reason.contains(" J") && reason.contains(" Pa"),
            std::format("Expected a located S04 rejection after the S08 exchange, got {}", reason));
    std::printf("S08 rollback | retained revision %llu in Day Time | %s\n",
                static_cast<unsigned long long>(fields.revision), reason.c_str());
}
} // namespace

void checkSeededContinuation() {
    Store store;
    WorkQueue workers{2};
    const auto initial = initialize(store, workers, 2, {42});
    if (!initial) {
        throw std::runtime_error(initial.error().reason);
    }
    const auto& origin = initial->sample;
    require(origin && origin == store.read() && origin->matter->fields->revision == 1 &&
                origin->time == simulation::time::deepTimeBoundary(0, 1).value() && initial->settings.seed == 42 &&
                initial->version == simulation::initialMixing::algorithmVersion,
            "S08 replay needs a single publication at time zero with its original metadata");
    checkMixture(*origin->matter->fields, initial->parameters.ironMassFraction);

    auto changed = *initial;
    changed.settings.seed = 43;
    Store replay{*changed.sample};
    require(changed.settings.seed != initial->settings.seed && changed.sample == origin &&
                replay.read()->matter == origin->matter && replay.read()->time == origin->time,
            "S08 replay must change only the retained seed");
    seededReplay::compareEvolution(store, replay, workers);
    checkRollback(store, workers);
}
} // namespace derivean::engine::test
