#include "CheckInitialBalance.hpp"
#include "calculation-acceptance/Expect.hpp"
#include "initial-planet/ControlInputs.hpp"
#include "initial-planet/fn/InitializePlanet.hpp"
#include <cstdio>

namespace derivean::engine::test {
namespace {
bool rejectsSingleShell(hydrostatic::Store& store, WorkQueue& workers) {
    const auto base = store.read();
    const auto revision = base ? base->matter->fields->revision : 0;
    const auto result = initialPlanet::initializePlanet(store, base, workers, 1,
                                                        simulation::test::initialControls::original, 1, 1, 0., 1. / 6);
    const auto current = store.read();
    const auto nextRevision = current ? current->matter->fields->revision : 0;
    if (result) {
        std::fprintf(stderr,
                     "S07 one shell, 1 M, 2400 K | revision %llu -> %llu, %zu points, center %.17g Pa, "
                     "force residual %.17g, expected rejection before publication\n",
                     static_cast<unsigned long long>(revision), static_cast<unsigned long long>(nextRevision),
                     result->planet.sample->matter->fields->extents.size(),
                     result->planet.radial.centralPressurePascals,
                     result->planet.balance.diagnostics.maximumRelativeForceResidual);
        return false;
    }
    const auto& failure = result.error();
    require(failure.occurrence.node == simulation::graph::noIndex && failure.reason.contains("shell"), failure.reason);
    std::printf("S07 one shell, revision %llu retained | %s\n", static_cast<unsigned long long>(revision),
                failure.reason.c_str());
    return current == base && nextRevision == revision;
}

void checkRejectedScenarios(hydrostatic::Store& store, WorkQueue& workers) {
    namespace controls = simulation::test::initialControls;
    const auto base = store.read();
    const auto revision = base ? base->matter->fields->revision : 0;
    const auto reject = [&](simulation::initialPlanet::Parameters parameters, std::string_view expected) {
        auto result =
            initialPlanet::initializePlanet(store, base, workers, 1, parameters, controls::shellCount, 1, 0, 1. / 6);
        require(!result && store.read() == base && (!base || base->matter->fields->revision == revision),
                "S07 rejected scenario published or replaced matter");
        const auto& reason = result.error().reason;
        require(reason.contains(expected), reason);
        std::printf("S07 revision %llu retained | %s\n", static_cast<unsigned long long>(revision), reason.c_str());
        return reason;
    };
    reject({.ironMassFraction = 0.31}, "sum to one");
    reject({.potentialTemperatureKelvin = 2163}, "Coexistence");
    reject({.potentialTemperatureKelvin = 2501}, "2501 K");
    const auto inventory = controls::prepareControl(controls::original, controls::shellCount).inventory;
    compare(inventory.at(0).kilograms, 1.791651e24, "S07 requested Fe kg", 5.e-16 * 1.791651e24);
    compare(inventory.at(1).kilograms, 4.180519e24, "S07 requested Mg2SiO4 kg", 5.e-16 * 4.180519e24);
    const auto failure = reject(controls::original, "outside occupied range");
    require(failure.contains("component 3") && failure.contains("q=[0, 0.015625]") && failure.contains(" Pa") &&
                failure.contains("J/(kg K)") && failure.contains("shell mass"),
            failure);
}
} // namespace

void checkInitialBalance(hydrostatic::Store& store, WorkQueue& workers, const hydrostatic::Initialization& initial,
                         const simulation::hydrostatic::RadialInput& input, double forceLimit) {
    hydrostatic::Store empty;
    const bool rejectedFirst = rejectsSingleShell(empty, workers);
    const bool rejectedReplacement = rejectsSingleShell(store, workers);
    require(rejectedFirst && rejectedReplacement, "S07 one shell must leave empty and populated stores unchanged");
    checkRejectedScenarios(empty, workers);
    checkRejectedScenarios(store, workers);
    const auto& fields = *initial.sample->matter->fields;
    const auto gravity = initial.balance.mechanics.potentialEnergyJoules;
    const auto verify = [&](const world::MaterialFields& candidate) {
        return initialPlanet::verifyBalance(candidate, input.inventory, initial.radial, gravity);
    };
    const auto balance = verify(fields);
    require(balance.has_value() && balance->silicateMassKilograms == 0 && balance->gravitationalEnergyJoules == gravity,
            "S07 balance lost the pure Fe control or its S05 energy");
    auto altered = fields;
    altered.components.front().kilograms *= 2;
    const auto mass = verify(altered);
    require(!mass && mass.error().contains("kg"), "S07 accepted an altered component total");
    altered.components.front() = fields.components.front();
    altered.internalEnergyJoules.back() *= 2;
    const auto energy = verify(altered);
    require(!energy && energy.error().contains(" J"), "S07 accepted an altered internal energy total");

    // Perturb only the requested total at the last check, after S01, S04, S05 and S06 have succeeded.
    const auto refuse = [&](const auto& candidate, auto inventory, const auto& radial,
                            double gravitationalEnergyJoules) -> std::expected<void, std::string> {
        require(store.read() == initial.sample && candidate.revision == fields.revision + 1,
                "S07 exposed a candidate before its final balance check");
        auto different = inventory.front();
        different.kilograms *= 2;
        auto checked =
            initialPlanet::verifyBalance(candidate, std::span(&different, 1), radial, gravitationalEnergyJoules);
        require(!checked && checked.error().contains("kg"), "S07 accepted the wrong prescribed mass");
        return std::unexpected(checked.error());
    };
    auto replacement =
        hydrostatic::initializePlanet(store, initial.sample, workers, 2, input, 0, 0, forceLimit, refuse);
    require(!replacement && replacement.error().reason.contains("Initial Fe") && store.read() == initial.sample,
            "S07 final balance rejection changed the retained sample");
}
} // namespace derivean::engine::test
