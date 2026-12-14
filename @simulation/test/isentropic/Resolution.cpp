#include "isentropic/fn/Isentropic.hpp"
#include "mixture/Checks.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include <array>

namespace derivean::simulation::test {
namespace {
using namespace thermodynamics;

template <auto law, int referenceKelvin = 2400>
std::expected<ComponentEquilibrium, ThermodynamicError> relativeEntropy(double pressure, double temperature,
                                                                        EvaluationPurpose purpose) {
    auto state = law().evaluate(pressure, temperature, purpose);
    if (!state) {
        return state;
    }
    const auto reference = law().evaluate(0, referenceKelvin, EvaluationPurpose::condensedReference);
    if (!reference) {
        return std::unexpected(reference.error());
    }
    const double offset = reference->lower.specificEntropyJoulesPerKilogramKelvin;
    state->lower.specificEntropyJoulesPerKilogramKelvin -= offset;
    if (state->upper) {
        state->upper->specificEntropyJoulesPerKilogramKelvin -= offset;
    }
    return state;
}

template <int referenceKelvin> void checkLiquidusNeighbour(int& failures, double pressure) {
    const std::array laws{ironLaw(), forsteriteLaw()};
    const world::ComponentMass masses[]{{laws[0].component, 0.3}, {laws[1].component, 0.7}};
    auto shifted = laws;
    shifted[0].evaluate = relativeEntropy<ironLaw, referenceKelvin>;
    shifted[1].evaluate = relativeEntropy<forsteriteLaw, referenceKelvin>;
    const auto range = laws[1].temperatureRange(pressure, EvaluationPurpose::occupiedVolume);
    if (!range || range->transitionTemperaturesKelvin.empty()) {
        requireSimulationCondition(failures, false, "Silicate liquidus available near 13.16 GPa");
        return;
    }
    const double liquidus = range->transitionTemperaturesKelvin.back();
    for (const auto& model : {laws, shifted}) {
        const auto details =
            std::format("30/70, 1 kg, {} K reference, {} Pa, liquidus {} K, {} entropy", referenceKelvin, pressure,
                        liquidus, model[0].evaluate == laws[0].evaluate ? "original" : "shifted");
        const auto reference = evaluateAtPressureAndTemperature(masses, model, 0, referenceKelvin, {},
                                                                EvaluationPurpose::condensedReference);
        const auto edge = evaluateAtPressureAndTemperature(masses, model, pressure, liquidus);
        if (!mixture::accepted(failures, reference, details.c_str()) ||
            !mixture::accepted(failures, edge, details.c_str())) {
            continue;
        }
        const double target = reference->specificEntropyJoulesPerKilogramKelvin;
        const auto actual = evaluateAtPressureAndEntropy(masses, model, pressure, target);
        if (!mixture::accepted(failures, actual, details.c_str())) {
            continue;
        }
        const double difference = target - edge->specificEntropyJoulesPerKilogramKelvin;
        requireSimulationCondition(failures,
                                   difference == 0 ? actual->temperatureKelvin == liquidus
                                                   : difference * (actual->temperatureKelvin - liquidus) > 0,
                                   details.c_str());
        requireSimulationNear(failures, details.c_str(), actual->temperatureKelvin, liquidus, 1e-9, "K");
        requireSimulationNear(failures, details.c_str(), actual->specificEntropyJoulesPerKilogramKelvin, target, 1e-11,
                              "J/(kg K)");
        const auto direct = evaluateAtPressureAndTemperature(masses, model, pressure, actual->temperatureKelvin);
        if (mixture::accepted(failures, direct, details.c_str())) {
            requireSimulationCondition(failures,
                                       direct->specificEntropyJoulesPerKilogramKelvin ==
                                           actual->specificEntropyJoulesPerKilogramKelvin,
                                       details.c_str());
        }
    }
}

constexpr double energyReferencePressurePascals = 19.157e9;
constexpr double energyReferenceTemperatureKelvin = 2987;

template <auto law> double energyReference() {
    return law()
        .evaluate(energyReferencePressurePascals, energyReferenceTemperatureKelvin, EvaluationPurpose::occupiedVolume)
        .value()
        .lower.specificInternalEnergyJoulesPerKilogram;
}

template <auto law> ComponentLaw shiftedEnergyLaw() {
    auto shifted = law();
    shifted.minimumSpecificInternalEnergyJoulesPerKilogram -= energyReference<law>();
    shifted.evaluate = [](double pressure, double temperature, EvaluationPurpose purpose) {
        auto state = law().evaluate(pressure, temperature, purpose);
        if (state) {
            const double offset = energyReference<law>();
            state->lower.specificInternalEnergyJoulesPerKilogram -= offset;
            if (state->upper) {
                state->upper->specificInternalEnergyJoulesPerKilogram -= offset;
            }
        }
        return state;
    };
    return shifted;
}

void checkEnergyOrigin(int& failures) {
    const ComponentLaw laws[]{shiftedEnergyLaw<ironLaw>(), shiftedEnergyLaw<forsteriteLaw>()};
    const world::ComponentMass masses[]{{laws[0].component, 0.3}, {laws[1].component, 0.7}};
    constexpr double pressure = energyReferencePressurePascals;
    for (double offset : {-0.001, 0., 0.001}) {
        const double temperature = energyReferenceTemperatureKelvin + offset;
        const auto details = std::format("30/70, 1 kg, energy zero at 19.157 GPa and 2987 K, trial {} K", temperature);
        const auto direct = evaluateAtPressureAndTemperature(masses, laws, pressure, temperature);
        if (!mixture::accepted(failures, direct, details.c_str())) {
            continue;
        }
        const double energy = direct->internalEnergyJoules;
        requireSimulationCondition(failures, offset == 0 ? energy == 0 : offset * energy > 0, details.c_str());
        const auto inverse =
            evaluateAtPressureAndEntropy(masses, laws, pressure, direct->specificEntropyJoulesPerKilogramKelvin);
        if (mixture::accepted(failures, inverse, details.c_str())) {
            requireSimulationNear(failures, details.c_str(), inverse->temperatureKelvin, temperature, 1e-9, "K");
            requireSimulationNear(failures, details.c_str(), inverse->internalEnergyJoules, energy, 1e-6, "J");
        }
        const auto recovered = recoverFromVolumeAndEnergy(masses, laws, direct->volumeCubicMeters, energy);
        if (mixture::accepted(failures, recovered, details.c_str())) {
            requireSimulationNear(failures, details.c_str(), recovered->pressurePascals, pressure, 0.05, "Pa");
            requireSimulationNear(failures, details.c_str(), recovered->temperatureKelvin, temperature, 1e-6, "K");
        }
    }
}

void checkCloseTransitions(int& failures) {
    // At 12.139858802812208 GPa two solid transitions lie two binary64 temperatures apart on
    // macOS arm64. The exact crossing order and rounding can depend on the math library.
    constexpr double pressure = 12139858802.812208;
    constexpr double ironFraction = 0.95;
    const auto iron = ironLaw();
    const auto silicate = forsteriteLaw();
    const ComponentLaw laws[]{iron, silicate};
    const world::ComponentMass masses[]{{iron.component, ironFraction}, {silicate.component, 1 - ironFraction}};
    for (double temperature : {1050., 2800.}) {
        const auto direct = evaluateAtPressureAndTemperature(masses, laws, pressure, temperature);
        const auto details =
            std::format("95% Fe at {} Pa, {} K away from nearly coincident transitions", pressure, temperature);
        if (!mixture::accepted(failures, direct, details.c_str())) {
            continue;
        }
        const auto recovered =
            evaluateAtPressureAndEntropy(masses, laws, pressure, direct->specificEntropyJoulesPerKilogramKelvin);
        if (mixture::accepted(failures, recovered, details.c_str())) {
            requireSimulationNear(failures, details.c_str(), recovered->temperatureKelvin, temperature, 1e-9, "K");
        }
    }

    constexpr auto occupied = EvaluationPurpose::occupiedVolume;
    const auto metal = iron.temperatureRange(pressure, occupied);
    const auto rock = silicate.temperatureRange(pressure, occupied);
    if (!metal || !rock || metal->transitionTemperaturesKelvin.size() < 2 ||
        rock->transitionTemperaturesKelvin.empty()) {
        requireSimulationCondition(failures, false, "Both S04 solid transitions available at 12.139858802812208 GPa");
        return;
    }
    const auto entropy = [&](double temperature, bool upper) {
        const auto contribution = [&](const ComponentLaw& law) {
            const auto state = law.evaluate(pressure, temperature, occupied).value();
            return (upper && state.upper ? *state.upper : state.lower).specificEntropyJoulesPerKilogramKelvin;
        };
        return ironFraction * contribution(iron) + (1 - ironFraction) * contribution(silicate);
    };
    const double first = metal->transitionTemperaturesKelvin.at(1);
    const double second = rock->transitionTemperaturesKelvin.front();
    const double lower = entropy(std::min(first, second), true);
    const double upper = entropy(std::max(first, second), false);
    if (first != second && lower == upper) {
        mixture::rejected(failures, evaluateAtPressureAndEntropy(masses, laws, pressure, lower),
                          ThermodynamicFailure::ambiguousState, "Two temperatures represent the same target entropy");
    }
}
} // namespace

void checkEntropyResolution(int& failures) {
    checkCloseTransitions(failures);
    checkLiquidusNeighbour<2352>(failures, 13152097900.123831);
    checkLiquidusNeighbour<2353>(failures, 13179826554.598827);
    checkEnergyOrigin(failures);
    const std::array laws{ironLaw(), forsteriteLaw()};
    const world::ComponentMass masses[]{{laws[0].component, 0.3}, {laws[1].component, 0.7}};
    auto shifted = laws;
    shifted[0].evaluate = relativeEntropy<ironLaw>;
    shifted[1].evaluate = relativeEntropy<forsteriteLaw>;
    constexpr auto reference = EvaluationPurpose::condensedReference;
    const auto original = evaluateAtPressureAndTemperature(masses, laws, 0, 2400, {}, reference);
    const auto zero = evaluateAtPressureAndTemperature(masses, shifted, 0, 2400, {}, reference);
    requireSimulationCondition(failures, original && zero && zero->specificEntropyJoulesPerKilogramKelvin == 0,
                               "Set each component entropy to zero at the same condensed reference");
    if (!original || !zero) {
        return;
    }
    for (int pressureMegapascals = 19130; pressureMegapascals <= 19280; ++pressureMegapascals) {
        const double pressure = pressureMegapascals * 1e6;
        const auto expected =
            evaluateAtPressureAndEntropy(masses, laws, pressure, original->specificEntropyJoulesPerKilogramKelvin);
        const auto actual = evaluateAtPressureAndEntropy(masses, shifted, pressure, 0);
        const auto details = std::format("30/70, 1 kg, 2400 K reference, shifted entropy at {} Pa", pressure);
        if (!mixture::accepted(failures, expected, details.c_str()) ||
            !mixture::accepted(failures, actual, details.c_str())) {
            continue;
        }
        requireSimulationNear(failures, details.c_str(), actual->specificEntropyJoulesPerKilogramKelvin, 0, 1e-11,
                              "J/(kg K)");
        requireSimulationNear(failures, details.c_str(), actual->temperatureKelvin, expected->temperatureKelvin, 1e-9,
                              "K");
        requireSimulationNear(failures, details.c_str(), actual->volumeCubicMeters, expected->volumeCubicMeters, 1e-16,
                              "m³");
        requireSimulationNear(failures, details.c_str(), actual->internalEnergyJoules, expected->internalEnergyJoules,
                              1e-6, "J");
        for (std::size_t index = 0; index < laws.size(); ++index) {
            requireSimulationNear(failures, details.c_str(), actual->components.at(index).liquidMassKilograms,
                                  expected->components.at(index).liquidMassKilograms, 1e-13, "kg liquid");
        }
    }
}
} // namespace derivean::simulation::test
