#include "CheckPlanetDerivation.hpp"
#include "RunExpectations.hpp"
#include "interval/fn/Intervals.hpp"
#include "planet-run/fn/CompositionRefinement.hpp"
#include "planet-run/fn/PlanetDerivation.hpp"
#include "planet-run/schema/PlanetBindings.hpp"
#include "refinement-execution/fn/BeginRefinementSample.hpp"
#include <cstdio>
#include <limits>
#include <memory>
#include <stop_token>
#include <string_view>
#include <utility>
#include <vector>

namespace derivean::engine::test::planetChecks {
namespace {
enum class Fault {
    none,
    missingLayers,
    halfBindingEnergy,
    negativeInfiniteBindingEnergy,
    positiveInfiniteBindingEnergy,
    cancelledAfterRepair,
    foreignMatter
};

auto beginDerivedAttempt(seededPlanet::Store& store, const planetRun::Snapshot& coarse, Fault fault,
                         bool allowRefinement = true, std::stop_token cancellation = {}) {
    const auto unrefined = store.read();
    const auto prepared = simulation::time::prepareDeepTimeSample(unrefined->time).value();
    const auto root = simulation::interval::rootInterval(unrefined->matter->fields->revision);
    const auto pointLimit = coarse.initialPointCount + (allowRefinement ? planetRun::maximumAddedCompositionPoints : 0);
    refinement::RefinementLimits limits;
    limits.matter.maximumResultPoints = pointLimit;
    limits.maximumSpatialRepairs = 1;
    limits.budget.work = pointLimit * 100;

    // The sample outlives the attempt. The temporary source snapshot and its layer vector do not.
    auto derivation = planetRun::planetDerivation(planetRun::Snapshot{coarse}, cancellation);
    auto requests = planetRun::planetRefinementInputs(derivation, pointLimit);
    switch (fault) {
    case Fault::none:
    case Fault::cancelledAfterRepair:
        break;
    case Fault::missingLayers:
        // Keep the correct map in S09e. Only the S04 input loses its layer mapping.
        derivation.layerByPoint = std::make_shared<const std::vector<std::size_t>>();
        break;
    case Fault::halfBindingEnergy:
        derivation.bindingEnergyJoules *= 0.5;
        break;
    case Fault::negativeInfiniteBindingEnergy:
        derivation.bindingEnergyJoules = -std::numeric_limits<double>::infinity();
        break;
    case Fault::positiveInfiniteBindingEnergy:
        derivation.bindingEnergyJoules = std::numeric_limits<double>::infinity();
        break;
    case Fault::foreignMatter:
        // Same fields and revision, different view from the one S03 leased.
        derivation.source = std::make_shared<const world::MatterSnapshot>(*unrefined->matter);
        break;
    }
    return refinement::beginRefinementSample<planetRun::PlanetGraph, planetRun::PlanetBindings>(
        store, unrefined, prepared, root, std::move(requests), limits, {}, std::move(derivation));
}

void pauseAfterRepair(auto& attempt, WorkQueue& queue, const seededPlanet::Store::View& unrefined) {
    while (attempt.counts.spatialRepairs == 0) {
        const auto result = execution::executeSample(attempt, queue, 1);
        require(result == execution::ExecutionStatus::paused,
                result ? "refinement committed without a private repair" : result.error().reason);
    }
    const auto& original = *unrefined->matter->fields;
    require(attempt.working && attempt.working->matter && attempt.working->matter != unrefined->matter &&
                attempt.working->matter->fields->revision == original.revision &&
                attempt.working->matter->fields->extents.size() > original.extents.size() &&
                attempt.counts.spatialRepairs == 1 &&
                attempt.counts.refinedParents == planetRun::compositionInterfaceOwners && !attempt.published &&
                attempt.store.read() == unrefined,
            "a private repair must divide both parents and keep the original store boundary");
}

void checkDerivedRejection(seededPlanet::Store& store, const planetRun::Snapshot& coarse, WorkQueue& queue, Fault fault,
                           std::string_view expectedNode, std::string_view expectedReason,
                           bool allowRefinement = true) {
    const auto unrefined = store.read();
    std::stop_source cancellation;
    auto attempt = beginDerivedAttempt(store, coarse, fault, allowRefinement, cancellation.get_token());
    if (allowRefinement) {
        pauseAfterRepair(attempt, queue, unrefined);
    }
    if (fault == Fault::cancelledAfterRepair) {
        // The outer work queue keeps running so the derived node must observe its own token.
        cancellation.request_stop();
    }
    const auto result = execution::executeSample(attempt, queue);
    const auto& nodes = planetRun::PlanetGraph::plan.nodes;
    require(!result && result.error().occurrence.node < nodes.size() &&
                nodes[result.error().occurrence.node].name == expectedNode &&
                result.error().reason.contains(expectedReason),
            result ? "refinement accepted an invalid derived input" : result.error().reason);
    require(attempt.counts.spatialRepairs == (allowRefinement ? 1U : 0U) && !attempt.working && !attempt.lease &&
                !attempt.published && attempt.counts.acceptedIntervals == 0 && store.read() == unrefined,
            "a rejected derived result did not preserve the expected repair or store boundary");
}
} // namespace

void checkPlanetDerivation(const planetRun::Snapshot& coarse) {
    WorkQueue queue{1};
    seededPlanet::Store store{*coarse.sample};
    const auto unrefined = store.read();
    checkDerivedRejection(store, coarse, queue, Fault::missingLayers, "recoverPlanetMaterial",
                          "S08 layer mapping does not match the refinement source");
    checkDerivedRejection(store, coarse, queue, Fault::halfBindingEnergy, "integratePlanetGravity",
                          "S05 binding energy changed");
    checkDerivedRejection(store, coarse, queue, Fault::cancelledAfterRepair, "integratePlanetGravity",
                          "Gravity integration cancelled");
    for (const auto invalidEnergy : {Fault::negativeInfiniteBindingEnergy, Fault::positiveInfiniteBindingEnergy}) {
        for (const bool allowRefinement : {true, false}) {
            checkDerivedRejection(store, coarse, queue, invalidEnergy, "integratePlanetGravity",
                                  "invalid gravitational potential energy", allowRefinement);
        }
    }

    auto control = beginDerivedAttempt(store, coarse, Fault::none);
    pauseAfterRepair(control, queue, unrefined);
    auto foreign = beginDerivedAttempt(store, coarse, Fault::foreignMatter);
    const auto rejected = execution::executeSample(foreign, queue);
    require(!rejected && !rejected.error().reason.empty() && foreign.counts.evaluations == 0 && !foreign.published &&
                store.read() == unrefined && store.isActive(control.lease),
            "a foreign derivation source entered execution or displaced the paused attempt");

    const auto result = execution::executeSample(control, queue);
    require(result == execution::ExecutionStatus::committed && control.published && store.read() == control.published &&
                control.published->matter->fields->revision == unrefined->matter->fields->revision + 1 &&
                control.published->time == control.targetTime && control.bindings.material && control.bindings.gravity,
            result ? "surviving planet attempt did not publish the sample and both derived columns"
                   : result.error().reason);
    std::puts("S09h | private refinement, S04/S05 rollback, foreign source and input lifetime PASS");
}
} // namespace derivean::engine::test::planetChecks
