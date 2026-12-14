#include "SimulationTestSupport.hpp"
#include "initial-planet/Measurements.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/Mixture.hpp"
#include <algorithm>
#include <array>
#include <format>
#include <numeric>
#include <stdexcept>

namespace derivean::simulation::test::initialControls {
namespace {
using thermodynamics::ComponentPhases;
using thermodynamics::ThermodynamicState;

void checkPhase(int& failures, const std::string& location, const ComponentPhases& actual,
                const ComponentPhases& expected, const world::ComponentMass& component) {
    const auto description = std::format("{} | component {}", location, component.component);
    requireSimulationCondition(failures,
                               component.component == actual.component && component.component == expected.component &&
                                   actual.solidMassKilograms >= 0 && actual.liquidMassKilograms >= 0 &&
                                   actual.solidVolumeCubicMeters >= 0 && actual.liquidVolumeCubicMeters >= 0,
                               (description + " nonnegative phases").c_str());
    const double volume = expected.solidVolumeCubicMeters + expected.liquidVolumeCubicMeters;
    requireSimulationNear(failures, description.c_str(), actual.solidMassKilograms + actual.liquidMassKilograms,
                          component.kilograms, 1.e-15 * component.kilograms, "kg");
    requireSimulationNear(failures, description.c_str(), actual.solidMassKilograms, expected.solidMassKilograms,
                          1.e-10 * component.kilograms, "kg solid");
    requireSimulationNear(failures, description.c_str(), actual.liquidMassKilograms, expected.liquidMassKilograms,
                          1.e-10 * component.kilograms, "kg liquid");
    requireSimulationNear(failures, description.c_str(), actual.solidVolumeCubicMeters, expected.solidVolumeCubicMeters,
                          1.e-10 * volume, "m^3 solid");
    requireSimulationNear(failures, description.c_str(), actual.liquidVolumeCubicMeters,
                          expected.liquidVolumeCubicMeters, 1.e-10 * volume, "m^3 liquid");
}

ThermodynamicState checkRecovery(int& failures, const std::string& location, const hydrostatic::RadialShell& shell,
                                 double referenceEntropy) {
    const std::array laws{thermodynamics::ironLaw(), thermodynamics::forsteriteLaw()};
    // Select any coexistence split by energy independently of the entropy constraint used by S06.
    auto forward = thermodynamics::evaluateAtPressureAndTemperature(
        shell.components, laws, shell.pressurePascals, shell.temperatureKelvin,
        {.internalEnergyJoules = shell.internalEnergyJoules});
    auto recovered = thermodynamics::recoverFromVolumeAndEnergy(shell.components, laws, shell.volumeCubicMeters,
                                                                shell.internalEnergyJoules);
    if (!forward || !recovered) {
        throw std::runtime_error(std::format("{} | {}: {}", location,
                                             forward ? "volume and energy" : "pressure and temperature",
                                             forward ? recovered.error().reason : forward.error().reason));
    }
    const auto* label = location.c_str();
    requireSimulationNear(failures, label, forward->volumeCubicMeters, shell.volumeCubicMeters,
                          1.e-14 * shell.volumeCubicMeters, "m^3");
    requireSimulationNear(failures, label, forward->specificEntropyJoulesPerKilogramKelvin, referenceEntropy, 1.e-9,
                          "J/(kg K) forward");
    requireSimulationNear(failures, label, recovered->pressurePascals, shell.pressurePascals, 0.05, "Pa");
    requireSimulationNear(failures, label, recovered->temperatureKelvin, shell.temperatureKelvin, 1.e-6, "K");
    requireSimulationNear(failures, label, recovered->specificEntropyJoulesPerKilogramKelvin, referenceEntropy, 1.e-9,
                          "J/(kg K) recovered");
    requireSimulationCondition(failures,
                               recovered->purpose == thermodynamics::EvaluationPurpose::occupiedVolume &&
                                   recovered->volumeCubicMeters == shell.volumeCubicMeters &&
                                   recovered->internalEnergyJoules == shell.internalEnergyJoules &&
                                   recovered->components.size() == 2 && forward->components.size() == 2,
                               (location + " occupied state preserves volume, energy and both constituents").c_str());
    double volume = 0;
    for (std::size_t index = 0; index < 2; ++index) {
        const auto& phases = recovered->components.at(index);
        checkPhase(failures, location, phases, forward->components.at(index), shell.components.at(index));
        volume += phases.solidVolumeCubicMeters + phases.liquidVolumeCubicMeters;
    }
    requireSimulationNear(failures, label, volume, shell.volumeCubicMeters, 1.e-14 * shell.volumeCubicMeters,
                          "m^3 from phases");
    return std::move(*recovered);
}

} // namespace

void reportSample(const std::string& inputs, double coordinate, const ThermodynamicState& state, double kilograms) {
    const auto row =
        std::format("[sample] {} q={} p={} Pa T={} K density={} kg/m^3 u={} J/kg s={} J/(kg K)", inputs, coordinate,
                    state.pressurePascals, state.temperatureKelvin, state.densityKilogramsPerCubicMeter,
                    state.internalEnergyJoules / kilograms, state.specificEntropyJoulesPerKilogramKelvin);
    std::string phases;
    for (const auto& component : state.components) {
        phases += std::format(" | {} solid,liquid mass={},{}, volume={},{}", component.component,
                              component.solidMassKilograms / kilograms, component.liquidMassKilograms / kilograms,
                              component.solidVolumeCubicMeters / state.volumeCubicMeters,
                              component.liquidVolumeCubicMeters / state.volumeCubicMeters);
    }
    std::printf("%s%s\n", row.c_str(), phases.c_str());
}

Measurements inspectShells(int& failures, const std::string& inputs, const initialPlanet::Parameters& parameters,
                           double referenceEntropy, const hydrostatic::RadialSolution& solution) {
    Measurements totals;
    double previousVolumePerKilogram = 0;
    double previousEnthalpyPerKilogram = 0;
    double previousPressurePascals = 0;
    double innerFraction = 0;
    double innerPressure = solution.centralPressurePascals;
    for (std::size_t index = 0; index < solution.shells.size(); ++index) {
        const auto& shell = solution.shells[index];
        const double coordinate = std::midpoint(shell.innerMassFraction, shell.outerMassFraction);
        const auto location =
            std::format("{} | q={} p={} Pa T={} K", inputs, coordinate, shell.pressurePascals, shell.temperatureKelvin);
        const double position = static_cast<double>(index + 1) / static_cast<double>(solution.shells.size());
        const double outerFraction = position * position * position;
        requireSimulationCondition(
            failures,
            shell.innerMassFraction == innerFraction && shell.outerMassFraction == outerFraction &&
                shell.innerPressurePascals == innerPressure && innerPressure > shell.pressurePascals &&
                shell.pressurePascals > shell.outerPressurePascals && shell.components.size() == 2 &&
                shell.components.front().component == thermodynamics::ironComponent &&
                shell.components.back().component == thermodynamics::forsteriteComponent,
            (location + " cubic mass grid, continuous pressure and component keys").c_str());
        const double iron = shell.components.at(0).kilograms;
        const double silicate = shell.components.at(1).kilograms;
        const double expected = (outerFraction - innerFraction) * parameters.massKilograms;
        requireSimulationNear(failures, location.c_str(), iron, expected * parameters.ironMassFraction,
                              1.e-15 * expected, "kg Fe");
        requireSimulationNear(failures, location.c_str(), silicate, expected * parameters.silicateMassFraction,
                              1.e-15 * expected, "kg Mg2SiO4");
        const auto state = checkRecovery(failures, location, shell, referenceEntropy);
        const double kilograms = iron + silicate;
        const double volumePerKilogram = shell.volumeCubicMeters / kilograms;
        requireSimulationNear(failures, location.c_str(), state.densityKilogramsPerCubicMeter, 1 / volumePerKilogram,
                              1.e-15 / volumePerKilogram, "kg/m^3");
        const double enthalpyPerKilogram =
            shell.internalEnergyJoules / kilograms + shell.pressurePascals * volumePerKilogram;
        if (index > 0) {
            // Fixed composition, ds = 0. The mean dh/dp lies between the endpoint specific volumes.
            const double slope =
                (previousEnthalpyPerKilogram - enthalpyPerKilogram) / (previousPressurePascals - shell.pressurePascals);
            requireSimulationCondition(failures, previousVolumePerKilogram <= slope && slope <= volumePerKilogram,
                                       std::format("{} | enthalpy slope {} in [{},{}] m^3/kg", location, slope,
                                                   previousVolumePerKilogram, volumePerKilogram)
                                           .c_str());
        }
        if (currentTest.verbose) {
            reportSample(inputs, coordinate, state, kilograms);
        }
        totals.ironKilograms += iron;
        totals.silicateKilograms += silicate;
        totals.liquidIronKilograms += state.components.at(0).liquidMassKilograms;
        totals.liquidSilicateKilograms += state.components.at(1).liquidMassKilograms;
        totals.volumeCubicMeters += shell.volumeCubicMeters;
        totals.internalEnergyJoules += shell.internalEnergyJoules;
        totals.maximumEntropyErrorJoulesPerKilogramKelvin =
            std::max(totals.maximumEntropyErrorJoulesPerKilogramKelvin,
                     std::abs(state.specificEntropyJoulesPerKilogramKelvin - referenceEntropy));
        previousVolumePerKilogram = volumePerKilogram;
        previousEnthalpyPerKilogram = enthalpyPerKilogram;
        previousPressurePascals = shell.pressurePascals;
        innerFraction = outerFraction;
        innerPressure = shell.outerPressurePascals;
    }
    requireSimulationCondition(failures, innerFraction == 1 && innerPressure == 0,
                               (inputs + " all mass ends at a free face at 0 Pa").c_str());
    return totals;
}
} // namespace derivean::simulation::test::initialControls
