#include "SimulationTestSupport.hpp"
#include "planet-initialization/fn/InitializePlanet.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"
#include "thermodynamics/fn/Mixture.hpp"
#include "thermodynamics/fn/MixtureComposition.hpp"
#include "thermodynamics/fn/RecoverMaterialStates.hpp"
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <format>
#include <limits>
#include <vector>

namespace derivean::simulation::test {
namespace {
using namespace thermodynamics;

void checkColdAndVacuum(int& failures) {
    const std::array laws{ironLaw(), forsteriteLaw()};
    const std::array mixture{world::ComponentMass{ironComponent, 300.0},
                             world::ComponentMass{forsteriteComponent, 700.0}};
    for (const double temperatureKelvin : {0.0, 250.0, 300.0}) {
        const auto forward = evaluateAtPressureAndTemperature(mixture, laws, 0.0, temperatureKelvin);
        requireSimulationCondition(failures, forward.has_value(),
                                   std::format("Vacuum 0 Pa at {} K must succeed", temperatureKelvin).c_str());
        if (!forward) {
            continue;
        }
        requireSimulationCondition(failures, forward->pressurePascals == 0.0, "0 Pa pressure");
        requireSimulationCondition(failures, forward->temperatureKelvin == temperatureKelvin, "cold crust temperature");
        requireSimulationCondition(failures,
                                   forward->components.size() == 2 &&
                                       forward->components[0].liquidMassKilograms == 0.0 &&
                                       forward->components[1].liquidMassKilograms == 0.0,
                                   "Cold crust at 0 Pa is completely solid");
        if (temperatureKelvin == 0.0) {
            requireSimulationCondition(failures, forward->internalEnergyJoules == 0.0, "0 K ground state energy");
        }
        const auto recovered =
            recoverFromVolumeAndEnergy(mixture, laws, forward->volumeCubicMeters, forward->internalEnergyJoules);
        requireSimulationCondition(failures, recovered.has_value(),
                                   std::format("Recover 0 Pa at {} K must succeed", temperatureKelvin).c_str());
        if (recovered) {
            requireSimulationNear(failures, "recovered vacuum pressure", recovered->pressurePascals, 0.0, 1.0e-6, "Pa");
            requireSimulationNear(failures, "recovered cold temperature", recovered->temperatureKelvin,
                                  temperatureKelvin, 1.0e-9, "K");
        }
        const double expandedVolume = 2.5 * forward->volumeCubicMeters;
        const auto relaxed = recoverFromVolumeAndEnergy(mixture, laws, expandedVolume, forward->internalEnergyJoules);
        requireSimulationCondition(failures,
                                   relaxed.has_value() && relaxed->pressurePascals == 0.0 &&
                                       relaxed->volumeCubicMeters == expandedVolume &&
                                       relaxed->internalEnergyJoules == forward->internalEnergyJoules,
                                   "Uncompressed low-density volume returns 0 Pa cleanly");
        if (relaxed) {
            requireSimulationNear(failures, "relaxed bulk density", relaxed->densityKilogramsPerCubicMeter,
                                  1000.0 / expandedVolume, 1.0e-12, "kg/m^3");
            requireSimulationNear(failures, "relaxed temperature", relaxed->temperatureKelvin, temperatureKelvin,
                                  1.0e-9, "K");
        }
    }
}

void checkMeltingAndMonotonicity(int& failures) {
    for (const auto& equation : defaultMaterialEquationsOfState) {
        for (const double pressurePascals : {0.0, 1.0e9, 50.0e9, 150.0e9, 400.0e9}) {
            const double solidusKelvin = solidusTemperatureKelvin(equation, pressurePascals);
            const double liquidusKelvin = liquidusTemperatureKelvin(equation, pressurePascals);
            const double midpointKelvin = 0.5 * (solidusKelvin + liquidusKelvin);
            const auto solidState = evaluateMaterialProperties(equation, pressurePascals, solidusKelvin - 1.0);
            const auto halfState = evaluateMaterialProperties(equation, pressurePascals, midpointKelvin);
            const auto liquidState = evaluateMaterialProperties(equation, pressurePascals, liquidusKelvin + 1.0);
            requireSimulationCondition(failures, solidusKelvin < liquidusKelvin, "Liquidus exceeds solidus");
            requireSimulationCondition(failures, solidState.liquidMassFraction == 0.0,
                                       "below solidus liquid fraction is zero");
            requireSimulationNear(failures, "midpoint melting fraction", halfState.liquidMassFraction, 0.5, 1.0e-14,
                                  "kg/kg");
            requireSimulationCondition(failures, liquidState.liquidMassFraction == 1.0,
                                       "above liquidus liquid fraction is one");
            const double solidVolume =
                solidState.solidVolumeCubicMetersPerKilogram + solidState.liquidVolumeCubicMetersPerKilogram;
            const double liquidVolume =
                liquidState.solidVolumeCubicMetersPerKilogram + liquidState.liquidVolumeCubicMetersPerKilogram;
            requireSimulationCondition(failures, liquidVolume > solidVolume,
                                       "Melting and heating expand specific volume");
            requireSimulationCondition(failures,
                                       liquidState.specificInternalEnergyJoulesPerKilogram >
                                               halfState.specificInternalEnergyJoulesPerKilogram &&
                                           halfState.specificInternalEnergyJoulesPerKilogram >
                                               solidState.specificInternalEnergyJoulesPerKilogram,
                                       "Internal energy increases strictly across melting");
        }

        double previousDensity = 0.0;
        for (const double pressurePascals : {0.0, 1.0e6, 1.0e9, 25.0e9, 100.0e9, 400.0e9, 1000.0e9}) {
            const auto properties = evaluateMaterialProperties(equation, pressurePascals, 2000.0);
            const double density =
                1.0 / (properties.solidVolumeCubicMetersPerKilogram + properties.liquidVolumeCubicMetersPerKilogram);
            requireSimulationCondition(failures, density > previousDensity,
                                       "Density increases strictly with pressure at fixed temperature");
            previousDensity = density;
        }

        double previousHotDensity = std::numeric_limits<double>::infinity();
        for (const double temperatureKelvin : {0.0, 300.0, 1000.0, 2000.0, 4000.0, 8000.0, 12000.0}) {
            const auto properties = evaluateMaterialProperties(equation, 50.0e9, temperatureKelvin);
            const double density =
                1.0 / (properties.solidVolumeCubicMetersPerKilogram + properties.liquidVolumeCubicMetersPerKilogram);
            requireSimulationCondition(failures, density < previousHotDensity,
                                       "Density decreases strictly with temperature at fixed pressure");
            previousHotDensity = density;
        }
    }
}

void checkRoundTripAndConservation(int& failures) {
    const std::array laws{ironLaw(), forsteriteLaw()};
    const std::array mixtures{
        std::vector<world::ComponentMass>{{ironComponent, 1.0}},
        std::vector<world::ComponentMass>{{forsteriteComponent, 1.0}},
        std::vector<world::ComponentMass>{{ironComponent, 0.3}, {forsteriteComponent, 0.7}},
    };
    constexpr double epsilon = std::numeric_limits<double>::epsilon();
    for (const auto& inventory : mixtures) {
        for (const double pressurePascals : {0.0, 1.0e5, 1.0e9, 50.0e9, 150.0e9, 400.0e9}) {
            for (const double temperatureKelvin : {100.0, 300.0, 1836.0, 2400.0, 4200.0, 6000.0, 12000.0}) {
                const auto forward =
                    evaluateAtPressureAndTemperature(inventory, laws, pressurePascals, temperatureKelvin);
                requireSimulationCondition(
                    failures, forward.has_value(),
                    std::format("Forward {} Pa, {} K", pressurePascals, temperatureKelvin).c_str());
                if (!forward) {
                    continue;
                }
                const auto recovered = recoverFromVolumeAndEnergy(inventory, laws, forward->volumeCubicMeters,
                                                                  forward->internalEnergyJoules);
                const auto label = std::format("Round-trip {} Pa, {} K", pressurePascals, temperatureKelvin);
                requireSimulationCondition(failures, recovered.has_value(), label.c_str());
                if (!recovered) {
                    continue;
                }
                const double pressureTolerance = std::max(1.0e-3, 1.0e-11 * pressurePascals);
                requireSimulationNear(failures, label.c_str(), recovered->pressurePascals, pressurePascals,
                                      pressureTolerance, "Pa");
                requireSimulationNear(failures, label.c_str(), recovered->temperatureKelvin, temperatureKelvin, 1.0e-8,
                                      "K");
                requireSimulationNear(failures, label.c_str(), recovered->specificEntropyJoulesPerKilogramKelvin,
                                      forward->specificEntropyJoulesPerKilogramKelvin, 1.0e-9, "J/(kg K)");
                double summedVolume = 0.0;
                double summedEnergy = 0.0;
                for (std::size_t index = 0; index < inventory.size(); ++index) {
                    const auto& actual = recovered->components.at(index);
                    const auto& expected = forward->components.at(index);
                    const double mass = inventory[index].kilograms;
                    requireSimulationNear(failures, label.c_str(),
                                          actual.solidMassKilograms + actual.liquidMassKilograms, mass,
                                          4.0 * epsilon * mass, "kg");
                    requireSimulationNear(failures, label.c_str(), actual.liquidMassKilograms,
                                          expected.liquidMassKilograms, 1.0e-10 * mass, "kg liquid");
                    summedVolume += actual.solidVolumeCubicMeters + actual.liquidVolumeCubicMeters;
                    summedEnergy += mass * actual.specificInternalEnergyJoulesPerKilogram;
                }
                requireSimulationNear(failures, label.c_str(), summedVolume, forward->volumeCubicMeters,
                                      32.0 * epsilon * forward->volumeCubicMeters, "m^3");
                requireSimulationNear(failures, label.c_str(), summedEnergy, forward->internalEnergyJoules,
                                      64.0 * epsilon * std::max(1.0, std::abs(forward->internalEnergyJoules)), "J");

                const auto isentropic = evaluateAtPressureAndEntropy(inventory, laws, pressurePascals,
                                                                     forward->specificEntropyJoulesPerKilogramKelvin);
                requireSimulationCondition(failures, isentropic.has_value(), (label + " isentrope").c_str());
                if (isentropic) {
                    requireSimulationNear(failures, (label + " isentrope T").c_str(), isentropic->temperatureKelvin,
                                          temperatureKelvin, 1.0e-8, "K");
                }
            }
        }
    }
}

void checkRejectionsAndTiming(int& failures) {
    const std::array laws{ironLaw(), forsteriteLaw()};
    const std::array mixture{world::ComponentMass{ironComponent, 0.3}, world::ComponentMass{forsteriteComponent, 0.7}};
    using enum ThermodynamicFailure;
    const auto tooHot = evaluateAtPressureAndTemperature(mixture, laws, 1.0e9, 1.0e5);
    requireSimulationCondition(failures, !tooHot && tooHot.error().failure == unsupportedState,
                               "Reject temperature above maximum supported bound");
    const auto tooCompressed = evaluateAtPressureAndTemperature(mixture, laws, 1.5e12, 3000.0);
    requireSimulationCondition(failures, !tooCompressed && tooCompressed.error().failure == unsupportedState,
                               "Reject pressure above 1,000 GPa bound");
    const auto negativeEnergy = recoverFromVolumeAndEnergy(mixture, laws, 1.0e-3, -1.0);
    requireSimulationCondition(failures, !negativeEnergy && negativeEnergy.error().failure == unsupportedState,
                               "Reject negative internal energy below 0 K");
    const auto negativePressure = evaluateAtPressureAndTemperature(mixture, laws, -1.0, 300.0);
    requireSimulationCondition(failures, !negativePressure && negativePressure.error().failure == invalidInput,
                               "Reject negative pressure");

    auto invalidByerlee = forsteriteEquationOfState;
    invalidByerlee.internalFrictionCoefficient = -0.1;
    const bool rejectedFriction = !isValidMaterialEquationOfState(invalidByerlee);
    invalidByerlee = forsteriteEquationOfState;
    invalidByerlee.cohesionPascals = -1.0e6;
    requireSimulationCondition(failures,
                               isValidMaterialEquationOfState(forsteriteEquationOfState) &&
                                   isValidMaterialEquationOfState(ironEquationOfState) && rejectedFriction &&
                                   !isValidMaterialEquationOfState(invalidByerlee),
                               "Validate Byerlee friction/cohesion parameters and reject negative values");
    constexpr std::size_t volumeCount = 3200;
    std::vector<std::pair<double, double>> samples;
    samples.reserve(volumeCount);
    for (std::size_t index = 0; index < volumeCount; ++index) {
        const double fraction = static_cast<double>(index) / static_cast<double>(volumeCount - 1);
        const auto state =
            evaluateAtPressureAndTemperature(mixture, laws, fraction * 300.0e9, 300.0 + fraction * 5000.0).value();
        samples.emplace_back(state.volumeCubicMeters, state.internalEnergyJoules);
    }
    const auto started = std::chrono::steady_clock::now();
    double pressureChecksum = 0.0;
    for (const auto& [volumeCubicMeters, internalEnergyJoules] : samples) {
        const auto state = recoverFromVolumeAndEnergy(mixture, laws, volumeCubicMeters, internalEnergyJoules);
        if (!state) {
            requireSimulationCondition(failures, false, state.error().reason.c_str());
            return;
        }
        pressureChecksum += state->pressurePascals;
    }
    const double elapsedMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
    requireSimulationCondition(failures, std::isfinite(pressureChecksum) && pressureChecksum > 0.0,
                               "3,200-volume recovery benchmark produced finite pressures");
    if (currentTest.verbose) {
        std::printf("[thermodynamics] %zu volumes recovered in %.3f ms (%.3f us/volume)\n", volumeCount,
                    elapsedMilliseconds, (elapsedMilliseconds * 1000.0) / static_cast<double>(volumeCount));
    }
}

bool thermodynamicStatesBitwiseEqual(const ThermodynamicState& left, const ThermodynamicState& right) noexcept {
    if (std::memcmp(&left.pressurePascals, &right.pressurePascals, sizeof(double)) != 0 ||
        std::memcmp(&left.temperatureKelvin, &right.temperatureKelvin, sizeof(double)) != 0 ||
        std::memcmp(&left.volumeCubicMeters, &right.volumeCubicMeters, sizeof(double)) != 0 ||
        std::memcmp(&left.densityKilogramsPerCubicMeter, &right.densityKilogramsPerCubicMeter, sizeof(double)) != 0 ||
        std::memcmp(&left.internalEnergyJoules, &right.internalEnergyJoules, sizeof(double)) != 0 ||
        std::memcmp(&left.specificEntropyJoulesPerKilogramKelvin, &right.specificEntropyJoulesPerKilogramKelvin,
                    sizeof(double)) != 0 ||
        left.components.size() != right.components.size()) {
        return false;
    }
    for (std::size_t index = 0U; index < left.components.size(); ++index) {
        const auto& leftComponent = left.components[index];
        const auto& rightComponent = right.components[index];
        if (leftComponent.component != rightComponent.component ||
            std::memcmp(&leftComponent.solidMassKilograms, &rightComponent.solidMassKilograms, sizeof(double)) != 0 ||
            std::memcmp(&leftComponent.liquidMassKilograms, &rightComponent.liquidMassKilograms, sizeof(double)) != 0 ||
            std::memcmp(&leftComponent.solidVolumeCubicMeters, &rightComponent.solidVolumeCubicMeters,
                        sizeof(double)) != 0 ||
            std::memcmp(&leftComponent.liquidVolumeCubicMeters, &rightComponent.liquidVolumeCubicMeters,
                        sizeof(double)) != 0 ||
            std::memcmp(&leftComponent.specificInternalEnergyJoulesPerKilogram,
                        &rightComponent.specificInternalEnergyJoulesPerKilogram, sizeof(double)) != 0) {
            return false;
        }
    }
    return true;
}

void checkWarmStartBitwiseParity(int& failures) {
    const auto laws = defaultComponentLaws();
    const auto validatedLaws = validateComponentLaws(laws);
    requireSimulationCondition(failures, validatedLaws.has_value(),
                               "Default component laws validate for warm-start test");
    if (!validatedLaws) {
        return;
    }
    const std::array mixtures{
        std::vector<world::ComponentMass>{{ironComponent, 1.0}},
        std::vector<world::ComponentMass>{{forsteriteComponent, 1.0}},
        std::vector<world::ComponentMass>{{ironComponent, 0.30}, {forsteriteComponent, 0.70}},
        std::vector<world::ComponentMass>{
            {ironComponent, 0.12}, {forsteriteComponent, 0.58}, {basaltComponent, 0.20}, {felsicComponent, 0.10}},
    };
    const std::array pressuresPascals{0.0, 0.1e9, 1.0e9, 10.0e9, 50.0e9, 150.0e9, 300.0e9};
    const std::array temperaturesKelvin{300.0, 1600.0, 2400.0, 4200.0, 6000.0};

    std::size_t mismatchCount = 0U;
    double maximumPressureDifferencePascals = 0.0;
    for (const auto& mixture : mixtures) {
        for (const double pressurePascals : pressuresPascals) {
            for (const double temperatureKelvin : temperaturesKelvin) {
                const auto forward =
                    evaluateAtPressureAndTemperature(mixture, laws, pressurePascals, temperatureKelvin);
                if (!forward) {
                    continue;
                }
                const auto coldRecovered = recoverFromVolumeAndEnergy(
                    mixture, *validatedLaws, forward->volumeCubicMeters, forward->internalEnergyJoules, -1.0);
                if (!coldRecovered) {
                    ++mismatchCount;
                    continue;
                }
                const std::array warmGuessesPascals{
                    0.0,
                    std::max(1.0, pressurePascals * 0.5),
                    std::max(1.0, pressurePascals * 0.999),
                    pressurePascals,
                    std::min(900.0e9, std::max(1.0e6, pressurePascals * 1.001)),
                    std::min(900.0e9, pressurePascals * 1.5 + 1.0e8),
                };
                for (const double warmGuess : warmGuessesPascals) {
                    const auto warmRecovered = recoverFromVolumeAndEnergy(
                        mixture, *validatedLaws, forward->volumeCubicMeters, forward->internalEnergyJoules, warmGuess);
                    if (!warmRecovered || !thermodynamicStatesBitwiseEqual(*coldRecovered, *warmRecovered)) {
                        ++mismatchCount;
                        if (warmRecovered) {
                            maximumPressureDifferencePascals =
                                std::max(maximumPressureDifferencePascals,
                                         std::abs(coldRecovered->pressurePascals - warmRecovered->pressurePascals));
                        }
                    }
                }
            }
        }
    }
    requireSimulationCondition(
        failures, mismatchCount == 0U,
        std::format(
            "recoverFromVolumeAndEnergy cold == warm bitwise across 0..300 GPa (mismatches={}, maxDiff={:.3e} Pa)",
            mismatchCount, maximumPressureDifferencePascals)
            .c_str());

    // Single-component solidus/liquidus boundary ULP check (verifying constant-temperature bracket boundaryMargin
    // matches full evaluation across cold and warm recovery right at phase transitions).
    std::size_t boundaryMismatchCount = 0U;
    const std::array singleComponentKeys{ironComponent, forsteriteComponent, basaltComponent, felsicComponent};
    const std::array boundaryPressuresPascals{0.0, 1.0e9, 25.0e9, 120.0e9};
    const std::array boundaryEpsilonMultipliers{-64.0, -16.0, -4.0, -1.0, 0.0, 1.0, 4.0, 16.0, 64.0};
    for (const std::uint32_t componentKey : singleComponentKeys) {
        const auto* equation = findMaterialEquationOfState(laws, componentKey);
        if (equation == nullptr) {
            continue;
        }
        const std::vector<world::ComponentMass> pureMixture{{componentKey, 1.0}};
        for (const double pressurePascals : boundaryPressuresPascals) {
            const auto [solidusKelvin, liquidusKelvin] =
                solidusAndLiquidusTemperaturesKelvin(*equation, pressurePascals);
            const std::array boundaryTemperatures{solidusKelvin, liquidusKelvin};
            for (const double boundaryTemperature : boundaryTemperatures) {
                const auto forward =
                    evaluateAtPressureAndTemperature(pureMixture, laws, pressurePascals, boundaryTemperature);
                if (!forward) {
                    continue;
                }
                for (const double epsilonMultiplier : boundaryEpsilonMultipliers) {
                    const double perturbedEnergy = forward->internalEnergyJoules *
                                                   (1.0 + epsilonMultiplier * std::numeric_limits<double>::epsilon());
                    const auto coldBoundary = recoverFromVolumeAndEnergy(
                        pureMixture, *validatedLaws, forward->volumeCubicMeters, perturbedEnergy, -1.0);
                    if (!coldBoundary) {
                        ++boundaryMismatchCount;
                        continue;
                    }
                    const std::array warmBoundaryGuesses{
                        std::max(1.0, pressurePascals * 0.9),
                        pressurePascals,
                        std::min(900.0e9, pressurePascals * 1.1 + 1.0e7),
                    };
                    for (const double warmGuess : warmBoundaryGuesses) {
                        const auto warmBoundary = recoverFromVolumeAndEnergy(
                            pureMixture, *validatedLaws, forward->volumeCubicMeters, perturbedEnergy, warmGuess);
                        if (!warmBoundary || !thermodynamicStatesBitwiseEqual(*coldBoundary, *warmBoundary)) {
                            ++boundaryMismatchCount;
                        }
                    }
                }
            }
        }
    }
    requireSimulationCondition(
        failures, boundaryMismatchCount == 0U,
        std::format("recoverFromVolumeAndEnergy single-component solidus/liquidus boundary cold == warm bitwise "
                    "(mismatches={})",
                    boundaryMismatchCount)
            .c_str());

    // Also verify full planetary recoverMaterialStates cold == warm with perturbed warm-start pressures.
    planetInitialization::PlanetInitializationConfiguration planetConfiguration{};
    planetConfiguration.seed = 42U;
    planetConfiguration.subdivisionLevel = 2U;
    planetConfiguration.radialLayerCount = 8U;
    auto planet = planetInitialization::initializePlanet(planetConfiguration);
    requireSimulationCondition(failures, planet.has_value(), "Warm-start parity planet initializes");
    if (planet) {
        auto perturbedWarmStates = planet->material;
        for (std::size_t cellIndex = 0U; cellIndex < perturbedWarmStates.size(); ++cellIndex) {
            const double scale = (cellIndex % 2U == 0U) ? 0.985 : 1.015;
            perturbedWarmStates[cellIndex].pressurePascals *= scale;
        }
        const auto coldStates = recoverMaterialStates(*planet->matter->fields, laws);
        const auto warmStates = recoverMaterialStates(*planet->matter->fields, laws, nullptr, perturbedWarmStates);
        std::size_t planetMismatches = 0U;
        if (coldStates && warmStates && coldStates->size() == warmStates->size()) {
            for (std::size_t cellIndex = 0U; cellIndex < coldStates->size(); ++cellIndex) {
                if (!thermodynamicStatesBitwiseEqual((*coldStates)[cellIndex], (*warmStates)[cellIndex])) {
                    ++planetMismatches;
                }
            }
        } else {
            planetMismatches = 1U;
        }
        requireSimulationCondition(
            failures, planetMismatches == 0U,
            std::format("recoverMaterialStates cold == warm bitwise across entire L=2 planet (mismatches={})",
                        planetMismatches)
                .c_str());
    }
}
} // namespace

int runThermodynamicsTests() {
    int failures = 0;
    checkColdAndVacuum(failures);
    checkMeltingAndMonotonicity(failures);
    checkRoundTripAndConservation(failures);
    checkRejectionsAndTiming(failures);
    checkWarmStartBitwiseParity(failures);
    return failures;
}
} // namespace derivean::simulation::test
