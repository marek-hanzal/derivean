#include "SimulationTestSupport.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"
#include "thermodynamics/fn/Mixture.hpp"
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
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
} // namespace

int runThermodynamicsTests() {
    int failures = 0;
    checkColdAndVacuum(failures);
    checkMeltingAndMonotonicity(failures);
    checkRoundTripAndConservation(failures);
    checkRejectionsAndTiming(failures);
    return failures;
}
} // namespace derivean::simulation::test
