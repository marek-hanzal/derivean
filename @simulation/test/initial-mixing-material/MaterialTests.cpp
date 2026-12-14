#include "SimulationTestSupport.hpp"
#include "hydrostatic-material/fn/Material.hpp"
#include "initial-mixing-exchange/fn/Exchange.hpp"
#include "initial-mixing-material/fn/Material.hpp"
#include "initial-mixing-regions/fn/Propose.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <format>
#include <limits>
#include <stdexcept>

namespace derivean::simulation::test {
void checkMixingRejections(int& failures, const world::MaterialFields& fields,
                           const std::vector<thermodynamics::ThermodynamicState>& states);

namespace {
using initialMixing::inventories;
using initialMixing::verify;
using thermodynamics::forsteriteComponent;
using thermodynamics::ironComponent;
constexpr auto occupied = thermodynamics::EvaluationPurpose::occupiedVolume;

world::MaterialPointInput point(double offsetMeters, double ironKilograms, double silicateKilograms,
                                double pressurePascals, double temperatureKelvin, double upperShare = 0) {
    double cubicMeters = 0;
    double joules = 0;
    for (const auto& law : {thermodynamics::ironLaw(), thermodynamics::forsteriteLaw()}) {
        const double kilograms = law.component == ironComponent ? ironKilograms : silicateKilograms;
        if (kilograms == 0) {
            continue;
        }
        const auto equilibrium = law.evaluate(pressurePascals, temperatureKelvin, occupied).value();
        const auto contribute = [&](const thermodynamics::PhaseProperties& phase, double mass) {
            cubicMeters += mass * (phase.solidVolumeCubicMetersPerKilogram + phase.liquidVolumeCubicMetersPerKilogram);
            joules += mass * phase.specificInternalEnergyJoulesPerKilogram;
        };
        if (equilibrium.upper) {
            contribute(equilibrium.lower, kilograms * (1 - upperShare));
            contribute(*equilibrium.upper, kilograms * upperShare);
        } else {
            contribute(equilibrium.lower, kilograms);
        }
    }
    return {{{world::Vector3Double{offsetMeters, 0, 0},
              {offsetMeters + 2, 0, 0},
              {offsetMeters, 3, 0},
              {offsetMeters, 0, cubicMeters}}},
            {{ironComponent, ironKilograms}, {forsteriteComponent, silicateKilograms}},
            joules,
            {}};
}

auto recover(const world::MaterialFields& fields) {
    auto states = hydrostatic::recoverMaterialStates(fields);
    if (!states) {
        throw std::runtime_error(states.error().materialError.reason);
    }
    return std::move(*states);
}

// Derive the latent internal energy from the entropy jump and expansion work, independently of S04 interpolation.
double transitionEnergy(const thermodynamics::ComponentLaw& law, double pressure, double temperature, double share) {
    const auto equilibrium = law.evaluate(pressure, temperature, occupied).value();
    const auto& cold = equilibrium.lower;
    const auto& hot = equilibrium.upper.value();
    const double entropy = hot.specificEntropyJoulesPerKilogramKelvin - cold.specificEntropyJoulesPerKilogramKelvin;
    const double expansion = hot.solidVolumeCubicMetersPerKilogram + hot.liquidVolumeCubicMetersPerKilogram -
                             cold.solidVolumeCubicMetersPerKilogram - cold.liquidVolumeCubicMetersPerKilogram;
    return cold.specificInternalEnergyJoulesPerKilogram + share * (temperature * entropy - pressure * expansion);
}

world::MaterialFields settle(const world::MaterialFields& fields, std::span<const initialMixing::Inventory> stocks,
                             std::span<const initialMixing::Request> requests) {
    const auto allocations = initialMixing::exchange(stocks, requests);
    if (!allocations || allocations->size() != stocks.size()) {
        throw std::runtime_error(allocations ? "Missing allocation for a source" : allocations.error());
    }
    auto candidate = fields;
    for (std::size_t index = 0; index < allocations->size(); ++index) {
        const auto& allocation = allocations->at(index);
        const auto offset = fields.componentOffsets.at(index);
        candidate.components.at(offset).kilograms = allocation.ironKilograms;
        candidate.components.at(offset + 1).kilograms = allocation.silicateKilograms;
        candidate.internalEnergyJoules.at(index) = allocation.internalEnergyJoules;
    }
    return candidate;
}

void checkExchange(int& failures) {
    const auto metal = thermodynamics::ironLaw();
    const auto mineral = thermodynamics::forsteriteLaw();
    constexpr double pressure = 1.e10;
    const double meltingIron = metal.temperatureRange(pressure, occupied).value().transitionTemperaturesKelvin.back();
    const double meltingSilicate =
        mineral.temperatureRange(pressure, occupied).value().transitionTemperaturesKelvin.front();
    const std::array points{point(0, 3, 7, pressure, meltingIron, 0.25),
                            point(3, 6, 14, pressure, meltingSilicate, 0.5)};
    const auto fields = world::assembleMaterialFields(points, 1).value();
    const auto states = recover(*fields);
    const auto stocks = inventories(*fields, states).value();
    requireSimulationCondition(failures,
                               stocks.size() == 2 &&
                                   stocks[0].internalEnergyJoules == fields->internalEnergyJoules[0] &&
                                   stocks[1].internalEnergyJoules == fields->internalEnergyJoules[1],
                               "Retain the stored S01 joules even where rounding changes the sum of S04 contributions");
    const auto iron = transitionEnergy(metal, pressure, meltingIron, 0.25);
    const auto silicate = transitionEnergy(mineral, pressure, meltingSilicate, 0.5);
    requireSimulationNear(failures, "10 GPa, 3 kg Fe with one quarter liquid", stocks[0].ironJoulesPerKilogram, iron,
                          1.e-5, "J/kg Fe");
    requireSimulationNear(failures, "10 GPa, 14 kg Mg2SiO4 at half transition", stocks[1].silicateJoulesPerKilogram,
                          silicate, 1.e-5, "J/kg Mg2SiO4");
    for (std::size_t index = 0; index < stocks.size(); ++index) {
        const auto& stock = stocks[index];
        const double ironJoules = stock.ironKilograms * stock.ironJoulesPerKilogram;
        const double silicateJoules = stock.silicateKilograms * stock.silicateJoulesPerKilogram;
        const double scale =
            std::max({std::abs(stock.internalEnergyJoules), std::abs(ironJoules) + std::abs(silicateJoules),
                      states[index].pressurePascals * states[index].volumeCubicMeters});
        requireSimulationNear(failures, std::format("Point {} at 10 GPa, sum of contributions", index).c_str(),
                              ironJoules + silicateJoules, stock.internalEnergyJoules,
                              256 * std::numeric_limits<double>::epsilon() * scale, "J");
    }

    checkMixingRejections(failures, *fields, states);
    const auto zero = initialMixing::propose(*fields, stocks, {42, 0}).value();
    const auto control = settle(*fields, stocks, zero);
    requireSimulationCondition(failures,
                               zero.empty() && verify(*fields, control).has_value() &&
                                   control.components == fields->components &&
                                   control.internalEnergyJoules == fields->internalEnergyJoules,
                               "Zero amplitude preserves both S04 sources exactly");
    const std::array nearLimit{initialMixing::Request{0, 1, std::nextafter(3., 0.)}};
    const auto almostEmpty = settle(*fields, stocks, nearLimit);
    const auto balanced = verify(*fields, almostEmpty);
    requireSimulationCondition(
        failures, balanced && almostEmpty.components.front().kilograms == 3. - nearLimit[0].kilograms,
        balanced ? "One step below 3 kg retains the Fe residue and both point masses" : balanced.error().c_str());
    const std::array requests{initialMixing::Request{0, 1, 0.125}};
    const auto candidate = settle(*fields, stocks, requests);
    const auto checked = verify(*fields, candidate);
    requireSimulationCondition(failures, checked.has_value(),
                               checked ? "Equal 1/8 kg exchanges balance" : checked.error().c_str());
    const auto changed = recover(candidate);
    const auto result = inventories(candidate, changed).value();
    for (std::size_t index = 0; index < result.size(); ++index) {
        const double direction = index == 0 ? -1 : 1;
        const auto inputs = std::format("Point {} after 1/8 kg at 10 GPa", index);
        requireSimulationNear(failures, inputs.c_str(), result[index].internalEnergyJoules,
                              stocks[index].internalEnergyJoules + direction * (iron - silicate) / 8, 3.e-6, "J");
        requireSimulationCondition(
            failures,
            result[index].ironKilograms == stocks[index].ironKilograms + direction / 8 &&
                result[index].silicateKilograms == stocks[index].silicateKilograms - direction / 8 &&
                changed[index].densityKilogramsPerCubicMeter == states[index].densityKilogramsPerCubicMeter &&
                changed[index].pressurePascals != states[index].pressurePascals &&
                result[index].ironJoulesPerKilogram != stocks[index].ironJoulesPerKilogram,
            inputs.c_str());
    }
    requireSimulationCondition(failures, !inventories(candidate, states), "Reject stale source states after exchange");
}

void checkSolidTransition(int& failures) {
    constexpr double pressure = 23.e9;
    constexpr double share = 0.375;
    const auto mineral = thermodynamics::forsteriteLaw();
    const double temperature =
        mineral.temperatureRange(pressure, occupied).value().transitionTemperaturesKelvin.front();
    std::array points{point(0, 0, 1, pressure, temperature, share)};
    points.front().components.erase(points.front().components.begin());
    const auto fields = world::assembleMaterialFields(points, 1).value();
    const auto recovered = recover(*fields);
    const auto stock = inventories(*fields, recovered).value().at(0);
    requireSimulationCondition(failures,
                               recovered.at(0).components.at(0).liquidMassKilograms == 0 && stock.ironKilograms == 0 &&
                                   stock.silicateKilograms == 1,
                               "23 GPa silicate transition between two solids, no Fe entry");
    requireSimulationNear(failures, "23 GPa silicate with 3/8 upper solid", stock.silicateJoulesPerKilogram,
                          transitionEnergy(mineral, pressure, temperature, share), 1.e-5, "J/kg");
}

void checkImpossible(int& failures) {
    const std::array points{point(0, 0, 1, 1.e9, 2000), point(3, 1, 0, 1.e9, 2000)};
    const auto fields = world::assembleMaterialFields(points, 1).value();
    const auto states = recover(*fields);
    const auto stocks = inventories(*fields, states).value();
    requireSimulationCondition(failures,
                               stocks[0].ironKilograms == 0 && stocks[0].silicateJoulesPerKilogram < 0 &&
                                   stocks[1].silicateKilograms == 0 && stocks[1].ironJoulesPerKilogram > 0,
                               "1 GPa, 2000 K, pure sources retain signed energies and absent components");
    const std::array requests{initialMixing::Request{1, 0, 1}};
    const auto candidate = settle(*fields, stocks, requests);
    requireSimulationCondition(failures, verify(*fields, candidate).has_value(),
                               "Complete 1 kg swap conserves all inventories");
    const auto invalid = hydrostatic::recoverMaterialStates(candidate);
    requireSimulationCondition(
        failures,
        !invalid && invalid.error().point == 0 &&
            invalid.error().materialError.failure == thermodynamics::ThermodynamicFailure::unsupportedState &&
            invalid.error().materialError.reason.contains("1 kg") &&
            invalid.error().materialError.reason.contains("m³") && invalid.error().materialError.reason.contains(" J"),
        "Fe cannot fill the less dense silicate volume at the original 1 GPa iron energy");
    requireSimulationCondition(failures,
                               inventories(*fields, states).has_value() && verify(*fields, *fields).has_value(),
                               "Original pure sources survive the rejected candidate unchanged");
    if (currentTest.verbose && !invalid) {
        std::printf("[S04 rejection] %s\n", invalid.error().materialError.reason.c_str());
    }
}
} // namespace

int runMixingMaterialTests() {
    int failures = 0;
    checkExchange(failures);
    checkSolidTransition(failures);
    checkImpossible(failures);
    return failures;
}
} // namespace derivean::simulation::test
