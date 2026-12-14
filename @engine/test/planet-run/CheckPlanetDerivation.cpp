#include "CheckPlanetDerivation.hpp"
#include "RunExpectations.hpp"
#include "interval/fn/Intervals.hpp"
#include "motion-accuracy-edge/fn/ContactRefinements.hpp"
#include "planet-run/fn/PlanetDerivation.hpp"
#include "planet-run/schema/PlanetBindings.hpp"
#include "planet-run/schema/PlanetQueue.hpp"
#include "refinement-execution/fn/BeginRefinementSample.hpp"
#include <array>
#include <cmath>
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
    undefinedBindingEnergy,
    negativeInfiniteBindingEnergy,
    positiveInfiniteBindingEnergy,
    cancelledAfterRepair,
    foreignMatter
};

// Prescribe a local resolution demand on a conforming edge for the S09h transaction test.
// S10's separate accuracy fixture exercises the actual velocity criterion.
simulation::refinement::RefinementRequestLaw repairOnce(const world::MatterView& source, std::size_t limit) {
    return [source, limit](const world::MatterView& current, const simulation::graph::CalculationContext& context)
               -> std::expected<std::vector<simulation::refinement::RefinementCandidate>, std::string> {
        if (current != source) {
            return {};
        }
        namespace accuracy = simulation::motion::accuracy;
        const auto& extents = source->fields->extents;
        for (std::uint32_t first = 0; first < extents.size(); ++first) {
            for (std::uint32_t second = first + 1; second < extents.size(); ++second) {
                if (std::ranges::count_if(extents[first].cornersMeters, [&](const auto vertex) {
                        return std::ranges::contains(extents[second].cornersMeters, vertex);
                    }) != 3) {
                    continue;
                }
                const std::array demand{accuracy::MixedContact{first, second, 1, 1}};
                if (auto request = accuracy::contactRefinements(source, context, demand, limit, {})) {
                    return request;
                }
            }
        }
        return std::unexpected("no shared edge for the S09h transaction control");
    };
}

auto beginDerivedAttempt(seededPlanet::Store& store, const planetRun::Snapshot& coarse, Fault fault,
                         std::stop_token cancellation = {}) {
    const auto unrefined = store.read();
    const auto prepared = simulation::time::prepareDeepTimeSample(unrefined->time).value();
    const auto root = simulation::interval::rootInterval(unrefined->matter->fields->revision);
    const auto limits = planetRun::planetRefinementLimits(coarse.initialPointCount);
    simulation::refinement::RefinementInputs requests{repairOnce(unrefined->matter, limits.matter.maximumResultPoints)};

    // The sample outlives the attempt. The temporary source snapshot and its layer vector do not.
    auto derivation = planetRun::planetDerivation(planetRun::Snapshot{coarse}, cancellation);
    switch (fault) {
    case Fault::none:
        // Force an S10 cut on the same root for which S09e requests a spatial split.
        derivation.motionLimits.maximumSubstepSeconds = 3;
        break;
    case Fault::cancelledAfterRepair:
        break;
    case Fault::missingLayers:
        derivation.layerByPoint = std::make_shared<const std::vector<std::size_t>>();
        break;
    case Fault::halfBindingEnergy:
        derivation.mechanics.potentialEnergyJoules *= 0.5;
        break;
    case Fault::undefinedBindingEnergy:
        derivation.mechanics.potentialEnergyJoules = std::numeric_limits<double>::quiet_NaN();
        break;
    case Fault::negativeInfiniteBindingEnergy:
        derivation.mechanics.potentialEnergyJoules = -std::numeric_limits<double>::infinity();
        break;
    case Fault::positiveInfiniteBindingEnergy:
        derivation.mechanics.potentialEnergyJoules = std::numeric_limits<double>::infinity();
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
                attempt.counts.spatialRepairs == 1 && attempt.counts.refinedParents >= 2 && !attempt.published &&
                attempt.counts.subdivisions == 0 && !attempt.bindings.stage &&
                attempt.bindings.history.report.rejectedSubsteps == 0 && attempt.store.read() == unrefined,
            "a private repair must divide the incident parents and keep the original store boundary");
}

void cancelAfterCut(seededPlanet::Store& store, const planetRun::Snapshot& coarse, WorkQueue& workers) {
    const auto unrefined = store.read();
    std::stop_source cancellation;
    auto attempt = beginDerivedAttempt(store, coarse, Fault::none, cancellation.get_token());
    pauseAfterRepair(attempt, workers, unrefined);
    const auto remapped = attempt.working->matter;
    planetRun::PlanetQueue queue{workers, cancellation.get_token()};
    while (!attempt.counts.subdivisions) {
        const auto result = execution::executeSample(attempt, queue, 1);
        require(result == execution::ExecutionStatus::paused,
                result ? "expected a motion cut on the refined mesh" : result.error().reason);
    }
    require(attempt.bindings.stage && attempt.bindings.stage->matter == remapped &&
                attempt.bindings.history.report.rejectedSubsteps == 1 && attempt.counts.acceptedIntervals == 0,
            "first motion cut retained the wrong mesh or charged the wrong trial");
    const auto pending = attempt.groups.at(0).roots.at(0).interval;
    cancellation.request_stop();
    const auto result = execution::executeSample(attempt, queue);
    require(!result && result.error().reason.contains("cancelled") && result.error().occurrence.interval == pending &&
                !attempt.working && !attempt.lease && !attempt.published && store.read() == unrefined,
            "cancellation after a motion cut lost the pending interval or changed the public boundary");
}

void checkDerivedRejection(seededPlanet::Store& store, const planetRun::Snapshot& coarse, WorkQueue& queue, Fault fault,
                           std::string_view expectedReason, bool afterRepair = false) {
    const auto unrefined = store.read();
    std::stop_source cancellation;
    auto attempt = beginDerivedAttempt(store, coarse, fault, cancellation.get_token());
    if (afterRepair) {
        pauseAfterRepair(attempt, queue, unrefined);
    }
    if (fault == Fault::cancelledAfterRepair) {
        cancellation.request_stop();
    }
    const auto result = execution::executeSample(attempt, queue);
    require(!result && result.error().reason.contains(expectedReason),
            result ? "refinement accepted an invalid derived input" : result.error().reason);
    require(attempt.counts.spatialRepairs == (afterRepair ? 1U : 0U) &&
                (afterRepair || attempt.counts.evaluations == 0) && !attempt.working && !attempt.lease &&
                !attempt.published && attempt.counts.acceptedIntervals == 0 && store.read() == unrefined,
            "a rejected derived result did not preserve the expected repair or store boundary");
}
} // namespace

void checkPlanetDerivation(const planetRun::Snapshot& coarse) {
    WorkQueue queue{1};
    seededPlanet::Store store{*coarse.sample};
    const auto unrefined = store.read();
    checkDerivedRejection(store, coarse, queue, Fault::missingLayers, "layer mapping");
    checkDerivedRejection(store, coarse, queue, Fault::halfBindingEnergy, "Remap changed binding energy", true);
    checkDerivedRejection(store, coarse, queue, Fault::cancelledAfterRepair, "cancelled", true);
    for (const auto invalidEnergy :
         {Fault::undefinedBindingEnergy, Fault::negativeInfiniteBindingEnergy, Fault::positiveInfiniteBindingEnergy}) {
        checkDerivedRejection(store, coarse, queue, invalidEnergy, "gravitational potential energy");
    }

    cancelAfterCut(store, coarse, queue);
    auto control = beginDerivedAttempt(store, coarse, Fault::none);
    pauseAfterRepair(control, queue, unrefined);
    auto foreign = beginDerivedAttempt(store, coarse, Fault::foreignMatter);
    const auto rejected = execution::executeSample(foreign, queue);
    require(!rejected && !rejected.error().reason.empty() && foreign.counts.evaluations == 0 &&
                foreign.counts.spatialRepairs == 0 && !foreign.published && store.read() == unrefined &&
                store.isActive(control.lease),
            "a foreign derivation source entered execution or displaced the paused attempt");

    const auto result = execution::executeSample(control, queue);
    require(result == execution::ExecutionStatus::committed && control.published && store.read() == control.published &&
                control.published->matter->fields->revision == unrefined->matter->fields->revision + 1 &&
                control.published->time == control.targetTime && control.bindings.stage &&
                control.bindings.stage->material.states.size() == control.published->matter->fields->extents.size() &&
                control.bindings.stage->gravity.mechanics.volumes.size() == control.bindings.layerByPoint.size() &&
                control.bindings.remapAllowanceJoules.has_value() && control.counts.spatialRepairs == 1 &&
                control.counts.subdivisions > 0 &&
                control.counts.acceptedIntervals == control.counts.subdivisions + 1 &&
                control.bindings.history.report.rejectedSubsteps == control.counts.subdivisions &&
                control.bindings.history.coveredSeconds ==
                    control.targetTime.elapsedSeconds - unrefined->time.elapsedSeconds,
            result ? "surviving planet attempt did not publish the sample and both derived columns"
                   : result.error().reason);
    // Two S05 integration bounds, S09e restriction and summation roundoff (docs/planet-adaptation.md).
    constexpr double relativeAllowance = 2 * 1e-4 + 1e-10 + 1024 * std::numeric_limits<double>::epsilon();
    const double expectedJoules = relativeAllowance * std::abs(coarse.mechanics.potentialEnergyJoules);
    compare(*control.bindings.remapAllowanceJoules, expectedJoules, "S09e gravitational remap allowance J");
    std::printf("S09h | private refinement, remap allowance %.17g J, %llu cuts, rollback and foreign source PASS\n",
                expectedJoules, static_cast<unsigned long long>(control.counts.subdivisions));
}
} // namespace derivean::engine::test::planetChecks
