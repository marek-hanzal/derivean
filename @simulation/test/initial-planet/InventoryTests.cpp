#include "SimulationTestSupport.hpp"
#include "hydrostatic-material/fn/Material.hpp"
#include "hydrostatic/fn/Radial.hpp"
#include "initial-planet/ControlInputs.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include <limits>

namespace derivean::simulation::test {
namespace initialControls {
namespace {
using initialPlanet::Parameters;
using thermodynamics::ThermodynamicFailure;

double referenceEntropy(thermodynamics::ComponentLaw law, double temperatureKelvin) {
    const auto state = law.evaluate(0, temperatureKelvin, thermodynamics::EvaluationPurpose::condensedReference);
    if (!state || state->upper) {
        throw std::runtime_error(std::format("Component {} at 0 Pa and {} K | {}", law.component, temperatureKelvin,
                                             state ? "ambiguous reference" : state.error().reason));
    }
    return state->lower.specificEntropyJoulesPerKilogramKelvin;
}

void checkInventory(int& failures, Parameters parameters, double ironKilograms, double silicateKilograms) {
    const auto inputs = describe(parameters, shellCount);
    const auto input = prepareControl(parameters, shellCount);
    const auto& layer = input.layers.at(0);
    requireSimulationCondition(
        failures,
        input.layers.size() == 1 && layer.outerMassFraction == 1 && layer.shellCount == shellCount &&
            layer.spacing == hydrostatic::ShellSpacing::uniformCubeRootMass && layer.components.size() == 2 &&
            input.inventory.size() == 2 && layer.temperatureKelvin == parameters.potentialTemperatureKelvin &&
            layer.liquidMassFractions.empty() && !layer.specificInternalEnergyJoulesPerKilogram &&
            layer.specificEntropyJoulesPerKilogramKelvin.has_value(),
        (inputs + " one uniform composition with entropy as the only thermal constraint").c_str());
    const auto check = [&](std::size_t index, std::uint32_t key, double fraction, double expectedKilograms) {
        const auto& amount = input.inventory.at(index);
        const auto& component = layer.components.at(index);
        requireSimulationCondition(
            failures, amount.component == key && component.component == key && component.massFraction == fraction,
            std::format("{} | key {} fraction {}", inputs, key, fraction).c_str());
        requireSimulationNear(failures, std::format("{} | key {}", inputs, key).c_str(), amount.kilograms,
                              expectedKilograms, 5.e-16 * expectedKilograms, "kg");
    };
    check(0, thermodynamics::ironComponent, parameters.ironMassFraction, ironKilograms);
    check(1, thermodynamics::forsteriteComponent, parameters.silicateMassFraction, silicateKilograms);
    const double entropy = parameters.ironMassFraction *
                               referenceEntropy(thermodynamics::ironLaw(), parameters.potentialTemperatureKelvin) +
                           parameters.silicateMassFraction *
                               referenceEntropy(thermodynamics::forsteriteLaw(), parameters.potentialTemperatureKelvin);
    requireSimulationNear(failures, inputs.c_str(), layer.specificEntropyJoulesPerKilogramKelvin.value(), entropy,
                          1.e-15 * std::abs(entropy), "J/(kg K)");
}

void checkPhaseProbe(int& failures) {
    const auto input = prepareControl(original, shellCount);
    const auto& layer = input.layers.at(0);
    // Keep the original request. The caller has not copied the solved local temperature back into it.
    const hydrostatic::MaterialRequest request{
        input.inventory, 0.5, 84.e9, layer.temperatureKelvin, {}, layer.specificEntropyJoulesPerKilogramKelvin};
    const auto response = hydrostatic::evaluateMaterial(request);
    if (!response || !response->differentPhase || !response->temperatureKelvin) {
        throw std::runtime_error(
            std::format("84 GPa, 2400 K reference, 30/70 | {}",
                        response ? "missing temperature or phase probe" : response.error().reason));
    }
    using enum hydrostatic::PhaseProbe;
    const auto name = [](hydrostatic::PhaseProbe result) {
        return result == alternative ? "alternative" : result == unavailable ? "unavailable" : "unchanged";
    };
    const auto probe = [&](double pressure, hydrostatic::PhaseProbe expected) {
        const auto result = response->differentPhase(request, pressure);
        requireSimulationCondition(
            failures, result == expected,
            std::format("30/70 at 84 GPa, reference {} K, local {} K, probe {} Pa | expected {}, got {}",
                        request.temperatureKelvin, *response->temperatureKelvin, pressure, name(expected), name(result))
                .c_str());
    };
    probe(84.e9, unchanged);
    probe(84.001e9, unchanged);
    probe(1.e5, alternative);
    probe(0, unavailable);
}

void checkConflictingInputs(int& failures) {
    const auto reject = [&](const char* description, const auto& change) {
        auto input = prepareControl(original, shellCount);
        auto& layer = input.layers.at(0);
        change(layer);
        const auto material = hydrostatic::evaluateMaterial(
            {input.inventory,
             0.5,
             84.e9,
             layer.temperatureKelvin,
             {layer.liquidMassFractions, layer.specificInternalEnergyJoulesPerKilogram.transform([](double value) {
                  return value * original.massKilograms;
              })},
             layer.specificEntropyJoulesPerKilogramKelvin});
        const auto iteration = hydrostatic::initializeRadial(std::move(input));
        requireSimulationCondition(
            failures, !material && material.error().failure == ThermodynamicFailure::invalidInput,
            std::format("84 GPa, 2400 K reference, 30/70 material rejects {}", description).c_str());
        requireSimulationCondition(
            failures, !iteration && iteration.error().failure == hydrostatic::RadialFailure::invalidInput,
            std::format("2400 K reference, 30/70 initialization rejects {}", description).c_str());
    };
    reject("nonfinite entropy", [](auto& layer) {
        layer.specificEntropyJoulesPerKilogramKelvin = std::numeric_limits<double>::quiet_NaN();
    });
    reject("entropy and prescribed 1 MJ/kg", [](auto& layer) {
        layer.specificInternalEnergyJoulesPerKilogram = 1.e6;
    });
    reject("entropy and prescribed Fe liquid fraction", [](auto& layer) {
        layer.liquidMassFractions = {{thermodynamics::ironComponent, 1}};
    });
}

void checkRejections(int& failures) {
    using enum ThermodynamicFailure;
    const auto reject = [&](Parameters parameters, ThermodynamicFailure expected, std::size_t count = shellCount) {
        const auto input = initialPlanet::prepare(parameters, count);
        const auto description = std::format("{} | expected failure {}, got {}", describe(parameters, count),
                                             static_cast<int>(expected), input ? "accepted" : input.error().reason);
        requireSimulationCondition(failures,
                                   !input && input.error().failure == expected && !input.error().reason.empty(),
                                   description.c_str());
    };
    const double undefined = std::numeric_limits<double>::quiet_NaN();
    reject({}, invalidInput, 0);
    reject({}, invalidInput, 1);
    reject({}, invalidInput, std::numeric_limits<std::size_t>::max());
    reject({.massKilograms = 0}, invalidInput);
    reject({.massKilograms = -1}, invalidInput);
    reject({.massKilograms = std::numeric_limits<double>::infinity()}, invalidInput);
    reject({.massKilograms = std::numeric_limits<double>::denorm_min()}, numericalFailure);
    reject({.ironMassFraction = 0.31}, invalidInput);
    reject({.silicateMassFraction = 0.69}, invalidInput);
    reject({.ironMassFraction = -0.01, .silicateMassFraction = 1.01}, invalidInput);
    reject({.ironMassFraction = undefined}, invalidInput);
    reject({.potentialTemperatureKelvin = 0}, invalidInput);
    reject({.potentialTemperatureKelvin = undefined}, invalidInput);
    reject({.potentialTemperatureKelvin = 2163}, ambiguousState);
    reject({.potentialTemperatureKelvin = std::nextafter(2500., 2501.)}, unsupportedState);
}
} // namespace
} // namespace initialControls

int runInitialInventoryTests() {
    using namespace initialControls;
    int failures = 0;
    const auto [reference, composition, warmer, lighter] = variants(initialPlanet::Parameters{});
    requireSimulationCondition(
        failures, reference == initialPlanet::Parameters{5.0763445e24, 0.30, 0.70, 2400},
        (describe(reference, shellCount) + " | expected 5.0763445e24 kg, 30/70, 2400 K").c_str());
    // Decimal inventories from docs/initial-controls.md, independent of the binary64 products in prepare.
    checkInventory(failures, reference, 1.52290335e24, 3.55344115e24);
    checkInventory(failures, composition, 1.573666795e24, 3.502677705e24);
    checkInventory(failures, warmer, 1.52290335e24, 3.55344115e24);
    checkInventory(failures, lighter, 1.370613015e24, 3.198097035e24);
    checkInventory(failures, original, 1.791651e24, 4.180519e24);
    checkRejections(failures);
    checkPhaseProbe(failures);
    checkConflictingInputs(failures);
    return failures;
}
} // namespace derivean::simulation::test
