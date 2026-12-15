#include "Continuation.hpp"
#include "Evolution.hpp"
#include "calculation-acceptance/Expect.hpp"
#include "hydrostatic-balance/fn/Balance.hpp"
#include "hydrostatic-material/fn/Material.hpp"
#include "initial-equilibrium/fn/Solve.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include "seeded-planet/ObservedQueue.hpp"
#include "seeded-planet/fn/InitializePlanet.hpp"
#include "seeded-planet/fn/Redistribute.hpp"
#include "thermodynamic-graph/fn/PointThermodynamics.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include <cstdio>
#include <limits>

namespace derivean::engine::test {
namespace {
using seededPlanet::Store;
using simulation::initialMixing::Settings;

auto initialize(Store& store, WorkQueue& workers, std::size_t shellCount, Settings settings,
                simulation::initialPlanet::Parameters parameters = {}) {
    const auto base = store.read();
    seededStudy::ObservedQueue observed{{workers, CompletionOrder::unrestricted}, store, base};
    auto result = seededPlanet::initializePlanet(store, base, observed, 1, parameters, shellCount, 0, 0,
                                                 simulation::hydrostatic::coarseForceResidualLimit(0), settings);
    if (!result && !result.error().reason.contains("After exchange.")) {
        throw std::runtime_error(result.error().reason);
    }
    observed.check(20 * (3 * shellCount - 2));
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

// Repeat the exchange outside the engine graph. Serial recovery locates the first
// unsupported point independently of worker delivery and the geometry of the previous release.
std::string rejectionLocation(std::size_t shells, Settings settings, simulation::initialPlanet::Parameters parameters) {
    auto equilibrium = simulation::initialEquilibrium::solve(parameters, shells, 0, 0);
    if (!equilibrium) {
        throw std::runtime_error(equilibrium.error());
    }
    auto& points = equilibrium->geometry.points;
    const auto source = world::assembleMaterialFields(points, 1);
    if (!source) {
        throw std::runtime_error(source.error());
    }
    const auto material = simulation::hydrostatic::recoverMaterialStates(**source);
    if (!material) {
        throw std::runtime_error(material.error().materialError.reason);
    }
    if (const auto exchange = seededPlanet::redistribute(points, **source, *material, settings); !exchange) {
        throw std::runtime_error(exchange.error());
    }
    const auto candidate = world::assembleMaterialFields(points, 2);
    if (!candidate) {
        throw std::runtime_error(candidate.error());
    }
    const auto recovered = simulation::hydrostatic::recoverMaterialStates(**candidate);
    require(!recovered && recovered.error().point &&
                recovered.error().materialError.reason.contains("exceeds maximum supported pressure"),
            "S08 rollback control did not reach an unsupported occupied point after exchange");
    const auto point = *recovered.error().point;
    const auto& input = points.at(point);
    return std::format("After exchange. S04 shell {} {}", equilibrium->geometry.layerByPoint.at(point),
                       simulation::thermal::describePoint(point, input.components,
                                                          materialVolumeCubicMeters(input.extent),
                                                          input.internalEnergyJoules));
}

void checkRollback(Store& store, WorkQueue& workers) {
    const auto before = store.read();
    const auto fields = *before->matter->fields;
    const auto time = before->time;
    require(time.mode == simulation::time::TimeMode::DayTime && fields.revision == 3,
            "S08 rollback needs an evolved Day Time sample");
    constexpr std::size_t shells = 3;
    constexpr Settings settings{8, 1, 3'000'000};
    auto compressed = simulation::initialPlanet::Parameters{};
    compressed.massKilograms *= 9.0;
    const auto rejected = initialize(store, workers, shells, settings, compressed);
    const auto current = store.read();
    require(!rejected, "S08 published an inadmissible exchange");
    require(current == before && current->time == time, "failed S08 replacement changed the live sample or clock");
    compareMatter(*current->matter->fields, fields);
    const auto& reason = rejected.error().reason;
    const auto location = rejectionLocation(shells, settings, compressed);
    require(reason.contains(location) && reason.contains("component 2 ") && reason.contains("component 3 ") &&
                reason.contains("exceeds maximum supported pressure") && reason.contains(" m^3") &&
                reason.contains(" kg") && reason.contains(" J") && reason.contains(" Pa"),
            std::format("Expected S04 rejection at {}, got {}", location, reason));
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
