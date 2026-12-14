#include "CheckInitialBalance.hpp"
#include "calculation-acceptance/Expect.hpp"
#include "initial-planet/fn/InitializePlanet.hpp"

namespace derivean::engine::test {
void checkInitialBalance(hydrostatic::Store& store, WorkQueue& workers, const hydrostatic::Initialization& initial,
                         const simulation::hydrostatic::RadialInput& input, double forceLimit) {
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
